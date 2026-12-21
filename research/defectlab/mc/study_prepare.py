"""One immutable preparation for an entire eligible SGC study."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from .calibration_runner import (INITIAL_RELAXATION, prepare_relaxed_bulk, launch,
                                 read_json, atomic_json, require, digest)
from .discovery_probe import verify_inputs, probe_costs
from .launcher import driver_command

POLICY = 'isotropic_zero_pressure_cg.v1'


def expected(root, cfg, matrix):
    metadata = read_json(root/'configuration/metadata.json')
    stage = cfg['design']['protocol'][int(matrix['stageId'])-1]
    require(matrix.get('initial_relaxation_policy') == POLICY and
            cfg['energy_model'].get('initial_relaxation_policy') == POLICY,
            'Unknown shared relaxation policy.')
    require(matrix['stageId']=='001' and len(cfg['design']['protocol'])==1
            and stage['kind'] in ('sgc_transmute','hybrid_c_sgc'),
            'Automatic preparation requires one frozen SGC stage.')
    st=cfg['design']['structure']
    require(st.get('atom_style')=='atomic' and st.get('boundary')==['p']*3,
            'Automatic preparation requires a fully periodic atomic bulk.')
    choice=matrix['conditions'][0]
    confirmed=(choice.get('discovery') or choice.get('calibration') or {}).get('confirm_manual_bulk')
    require((metadata.get('geometry')=='bulk' or (metadata.get('geometry') is None and confirmed is True))
            and not metadata.get('defect') and not metadata.get('defect_inserted')
            and not metadata.get('frozen_atom_ids') and not (metadata.get('mechanical') or {}).get('enabled'),
            'Automatic cell relaxation requires confirmed defect-free bulk.')
    verify_inputs(root,cfg['energy_model'])
    return stage


def prepared_init(root, path):
    original=(root/'sims_file/initialize.in').read_text(encoding='utf-8')
    value,n=re.subn(r'(?m)^read_data configuration/structure\.data[ \t]*$',
                    'read_data '+path,original)
    require(n==1,'Cannot bind the relaxed structure to initialization.')
    return value


def verify_report(root, cfg, folder, report_name, init_path):
    verify_inputs(root,cfg['energy_model'])
    report=read_json(folder/report_name)
    require(report.get('policy')==POLICY and report.get('input_fingerprints')==cfg['energy_model']['fingerprints']
            and report.get('minimization_count')==1 and report.get('status')=='converged','Relaxation provenance does not match this study.')
    require(digest(folder/'relaxed.data')==report.get('relaxed_structure_sha256'),
            'Relaxed geometry fingerprint mismatch.')
    if init_path:
        require((folder/'relaxed-initialize.in').read_text(encoding='utf-8')==prepared_init(root,init_path),
                'Relaxed initialization differs from the verified source.')
    return report


def verify_prepared_copy(root,cfg):
    return verify_report(root,cfg,root/'configuration','initial-relaxation.json','configuration/relaxed.data')


def get_prepared(root,matrix,cfg):
    expected(root,cfg,matrix)
    folder=root/'results'/'preparation'
    report=verify_report(root,cfg,folder,'relaxation.json',None)
    require(report.get('export_id')==matrix['exportId'],'Prepared structure belongs to a different study.')
    if matrix.get('discovery_mode')=='probe':
        costs=read_json(folder/'probe-costs.json')
        require(costs['relaxed_structure_sha256']==report['relaxed_structure_sha256']
                and digest(folder/'probe-costs.json')==report.get('probe_costs_sha256'),
                'Prepared probe costs do not match the relaxed geometry.')
    return folder,report


def copy_prepared(root,sub,folder,report):
    for name in ('relaxed.data','relaxation.log'):
        shutil.copyfile(folder/name,sub/'configuration'/name)
    atomic_json(sub/'configuration/initial-relaxation.json',report)
    (sub/'configuration/relaxed-initialize.in').write_text(
        prepared_init(root,'configuration/relaxed.data'),encoding='utf-8')


def ensure_prepared(root,matrix,cfg,allow_create):
    if (root/'results/preparation').is_dir():
        return get_prepared(root,matrix,cfg)
    require(allow_create,'Shared preparation is missing. Submit with bash submit.sh, not the production script directly.')
    # The lock prevents accidental concurrent preparation, never makes array tasks wait.
    lock=root/'results/.preparation.lock'
    lock.mkdir()
    try:
        if (root/'results/preparation').is_dir():
            return get_prepared(root,matrix,cfg)
        with tempfile.TemporaryDirectory(prefix='.simsforge-prepare-',dir=root) as tmp:
            out=Path(tmp)/'output'
            out.mkdir()
            cmd=driver_command(root)[:-2]+['-m','mc.study_prepare','--out',str(out)]
            with (root/'results/preparation-driver.log').open('w') as log:
                rc=subprocess.call(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT)
            if rc!=0:
                failed=root/'results/preparation-failed'
                if not failed.exists(): out.rename(failed)
                raise RuntimeError('Shared preparation failed; inspect results/preparation-driver.log and preparation-failed/.')
            out.rename(root/'results/preparation')
        return get_prepared(root,matrix,cfg)
    finally:
        lock.rmdir()


def main(out):
    root=Path.cwd()
    cfg=read_json(root/'config.json')
    matrix=read_json(root/'configuration/sgc-study.json')
    stage=expected(root,cfg,matrix)
    job=cfg['job']
    ranks=int(job.get('nodes',1))*int(job.get('mpi_processes_per_node',1))
    comm=None
    if ranks>1:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
        require(comm.Get_size()==ranks,'Preparation MPI rank count differs from job.')
    rank=comm.Get_rank() if comm is not None else 0
    os.environ['OMP_NUM_THREADS']=str(job.get('threads_per_process',1))
    # Private relative path shared by ranks; publish only the output directory.
    work=out.parent.relative_to(root)/'work'
    if rank==0: work.mkdir()
    if comm is not None: comm.Barrier()
    initialize,_,_,report=prepare_relaxed_bulk(
        {'active_types':stage['active_types'],'initial_relaxation':dict(INITIAL_RELAXATION)},work,out,comm)
    if report['status']!='converged':
        if rank==0: print('Shared relaxation failed stationarity screen: '+str(report),flush=True)
        raise RuntimeError('Initial relaxation did not reach energy/force and pressure criteria.')
    report={**report,'export_id':matrix['exportId'],'input_fingerprints':cfg['energy_model']['fingerprints']}
    if matrix.get('discovery_mode')=='probe':
        ref=stage['reference_type']
        solute=next(t for t in stage['active_types'] if t!=ref)
        with launch(comm,initialize) as (_,state):
            costs=probe_costs(state,ref,solute)
        if rank==0:
            atomic_json(out/'probe-costs.json',{'costs':costs,'relaxed_structure_sha256':report['relaxed_structure_sha256']})
            report['probe_costs_sha256']=digest(out/'probe-costs.json')
    if rank==0:
        atomic_json(out/'relaxation.json',report)
        print('Shared relaxation complete: '+str(report),flush=True)
    if comm is not None: comm.Barrier()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    try:
        main(parser.parse_args().out.resolve())
    except Exception:
        import traceback
        traceback.print_exc()
        if any(os.environ.get(k,'').isdigit() and int(os.environ[k])>1
               for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE')):
            from mpi4py import MPI
            MPI.COMM_WORLD.Abort(1)
        raise
