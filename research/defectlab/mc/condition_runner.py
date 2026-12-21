"""Run an SGC condition matrix without pooling dissimilar thermodynamic states."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from .replica_runner import INPUT_DIRS, main as replica_main, read, write
from .launcher import driver_command
from .discovery_probe import verify_inputs, range_from_costs
from .study_prepare import ensure_prepared, copy_prepared


def tasks(matrix):
    if matrix.get('schema') != 'simsforge.sgc-study.v1' or matrix.get('mode') not in ('known', 'calibrate'):
        raise ValueError('Unsupported SGC matrix.')
    rows = matrix['conditions']
    if not 1 <= len(rows) <= 100 or not 1 <= matrix['replicas'] <= 20:
        raise ValueError('Invalid condition or replica count.')
    for i, row in enumerate(rows, 1):
        if row['id'] != f'C{i:03}':
            raise ValueError('Invalid condition ID.')
        if matrix['mode'] == 'calibrate':
            yield row, None
        else:
            for replica in range(1, matrix['replicas']+1):
                yield row, replica


def execute_task(root, matrix, condition, replica, prepared=None):
    dest=root/'results'/'conditions'/condition['id']
    dest.mkdir(parents=True,exist_ok=True)
    name=f'replica-R{replica:02}' if replica is not None else 'calibration'
    status=dest/(name+'-status.json')
    lock=dest/(name+'.lock')
    lock.mkdir()
    try:
        if status.exists():
            raise FileExistsError('This condition task already ran. Start a fresh extraction.')
        with tempfile.TemporaryDirectory(prefix='.simsforge-condition-',dir=root) as td:
            sub=Path(td)
            for part in INPUT_DIRS:
                shutil.copytree(root/part,sub/part,ignore=shutil.ignore_patterns('__pycache__'))
            cfg=read(root/'config.json')
            relaxation=None
            if prepared is not None:
                folder,relaxation=prepared
                copy_prepared(root,sub,folder,relaxation)
            stage=cfg['design']['protocol'][int(matrix['stageId'])-1]
            stage['temperature_K']=condition['temperature_K']
            plan_path=sub/'sims_file'/'mc_plan.json'
            plan=read(plan_path)
            spec=next(s for s in plan['stages'] if s['id']==matrix['stageId'])
            if spec['kind'] not in ('sgc_transmute','hybrid_c_sgc'):
                raise ValueError('Invalid SGC study stage.')
            spec['temperature_K']=condition['temperature_K']
            write(sub/'config.json',cfg)
            probe=None
            if replica is not None:
                mode=matrix.get('discovery_mode')
                if mode in ('guided','probe'):
                    verify_inputs(sub,cfg['energy_model'])
                if mode=='probe' and prepared is not None:
                    d=condition['discovery']; ref=d['reference_type']
                    solute=next(t for t in d['active_types'] if t!=ref)
                    probe=range_from_costs(read(folder/'probe-costs.json')['costs'],ref,solute,
                                          condition['temperature_K'],d['index'],d['points'])
                    probe['fingerprints']=cfg['energy_model']['fingerprints']
                    probe['geometry']='Shared once-relaxed coordinates and volume; no trial relaxation.'
                    probe['initial_relaxation']=relaxation
                    mu=probe['delta_mu_eV']
                elif mode=='probe':
                    request=sub/'probe-request.json'
                    output=sub/'probe-result.json'
                    write(request,condition)
                    command=driver_command(sub)[:-2]+['-m','mc.discovery_probe','--request',str(request),'--out',str(output)]
                    with (dest/(name+'-probe.log')).open('x') as log:
                        rc=subprocess.call(command,cwd=sub,stdout=log,stderr=subprocess.STDOUT)
                    if rc!=0 or not output.is_file():
                        raise RuntimeError('Energy probe failed; see '+name+'-probe.log.')
                    probe=read(output)
                    mu=probe['delta_mu_eV']
                else:
                    mu=condition['delta_mu_eV']
                spec['delta_mu_eV']=stage['delta_mu_eV']=mu
                initialization=condition.get('initialization')
                if initialization is not None:
                    if mode!='guided' or relaxation is None or matrix.get('composition_initialization')!='target_offset_v1':
                        raise ValueError('Target-centered initialization requires a prepared guided bulk study.')
                    if initialization != condition['researchStudy'].get('initialization'):
                        raise ValueError('Initialization plan differs from the research manifest.')
                    row=initialization['replicas'][replica-1]
                    if row['id']!=f'R{replica:02}':
                        raise ValueError('Initialization replica identity mismatch.')
                    spec['composition_initialization']={**initialization,'replica':row['id'],'fraction':row['fraction']}
                    del spec['composition_initialization']['replicas']
            write(plan_path,plan)
            write(sub/'config.json',cfg)
            result=sub/'results';result.mkdir()
            if replica is not None:
                manifest=condition['researchStudy']
                if probe is not None:
                    manifest['protocol'][int(matrix['stageId'])-1]['deltaMuEV']=mu
                write(sub/'configuration'/'research-study.json',manifest)
                write(result/'research-study.json',manifest)
                rc=replica_main(sub,replica=replica)
                (dest/'replicas').mkdir(exist_ok=True)
                source=result/'replicas'/f'R{replica:02}'
                if source.exists():
                    if relaxation is not None:
                        write(source/'initial-relaxation.json',relaxation)
                    if probe is not None:
                        write(source/'discovery.json',probe)
                    source.rename(dest/'replicas'/source.name)
                source_status=result/(name+'-status.json')
                value=read(source_status) if source_status.exists() else {'id':f'R{replica:02}','exportId':manifest['exportId']}
                write(status,{**value,'returnCode':rc,'status':'complete' if rc==0 else 'failed'})
            else:
                if (dest/'calibration').exists() or (dest/'calibration-driver.log').exists():
                    raise FileExistsError('Calibration output already exists; use a fresh extraction.')
                config_path=sub/'configuration'/'calibration-input.json'
                write(config_path,condition['calibration'])
                command=driver_command(sub)[:-2]+['-m','mc.calibration_runner','--job',str(sub),'--config',str(config_path),'--out',str(dest/'calibration')]
                with (dest/'calibration-driver.log').open('x') as log:
                    rc=subprocess.call(command,cwd=sub,stdout=log,stderr=subprocess.STDOUT)
                if rc==0 and not (dest/'calibration'/'calibration.json').is_file():
                    rc=1
                report=read(dest/'calibration'/'calibration.json') if (dest/'calibration'/'calibration.json').is_file() else {}
                if rc==0 and report.get('status')!='converged':
                    rc=1
                write(status,{'id':condition['id'],'status':'converged' if rc==0 else ('unconverged' if report and report.get('status')!='converged' else 'failed'),'returnCode':rc})
            return rc
    except FileExistsError:
        raise
    except Exception as error:
        write(status,{'id':condition['id'] if replica is None else f'R{replica:02}',
                      'exportId':matrix['exportId']+'-'+condition['id'],'status':'failed','returnCode':1,'error':str(error)})
        print(f'{condition["id"]} {name}: {error}',file=sys.stderr,flush=True)
        return 1
    finally:
        lock.rmdir()


def main(root, index=None, prepare_only=False):
    root=Path(root).resolve()
    if any(int(os.environ.get(k,'1'))>1 for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE') if os.environ.get(k,'1').isdigit()):
        raise RuntimeError('Launch execute.py directly; it launches MPI internally.')
    matrix=read(root/'configuration'/'sgc-study.json')
    if read(root/'results'/'sgc-study.json')!=matrix:
        raise RuntimeError('The results study manifest does not match the configured study.')
    work=list(tasks(matrix))
    prepared=None
    if matrix.get('initial_relaxation_policy'):
        prepared=ensure_prepared(root,matrix,read(root/'config.json'),allow_create=index is None)
    if prepare_only:
        if prepared is None: raise ValueError('This study does not require shared preparation.')
        return 0
    if index is not None:
        if not 1<=index<=len(work):
            raise ValueError('Study task index out of range.')
        work=[work[index-1]]
    codes=[]
    for condition,replica in work:
        print(f'Running {condition["id"]} at {condition["temperature_K"]} K, '+(f'replica {replica}' if replica else 'adaptive calibration'),flush=True)
        codes.append(execute_task(root,matrix,condition,replica,prepared))
    return 0 if all(c==0 for c in codes) else 1


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replica',type=int,help='One-based flat condition/task index (scheduler array).')
    parser.add_argument('--prepare',action='store_true',help='Prepare the shared bulk geometry only.')
    args=parser.parse_args()
    try:
        return main(Path(__file__).resolve().parents[1],args.replica,args.prepare)
    except (OSError,ValueError,RuntimeError) as error:
        print('SGC condition runner: '+str(error),file=sys.stderr)
        return 1
