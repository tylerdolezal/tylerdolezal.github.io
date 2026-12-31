"""GC concentration/temperature matrix: one shared zero-pressure reference, independent replica tasks."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile
import sys
from .gc_reference import ensure_prepared, prepared_evidence, condition_report
from .replica_runner import INPUT_DIRS, main as replica_main, read, write

def tasks(matrix):
    if matrix.get('schema')!='simsforge.gc-study.v1' or type(matrix.get('replicas')) is not int or not 1<=matrix['replicas']<=20 or not 1<=len(matrix.get('conditions',[]))<=100:
        raise RuntimeError('Invalid GC study manifest')
    for i,condition in enumerate(matrix['conditions'],1):
        if condition['id']!=f'C{i:03}' or len(condition['researchStudy']['replicas'])!=matrix['replicas']:
            raise RuntimeError('Invalid GC condition identity')
        for rep in range(1,matrix['replicas']+1):yield condition,rep

def execute(root,matrix,condition,replica):
    destination=root/'results'/'conditions'/condition['id']
    name=f'R{replica:02}'
    destination.mkdir(parents=True,exist_ok=True)
    lock=destination/(name+'.lock');lock.mkdir()
    status=destination/('replica-'+name+'-status.json')
    try:
        if status.exists() or (destination/'replicas'/name).exists():raise FileExistsError('GC task already ran')
        with tempfile.TemporaryDirectory(prefix='.gc-condition-',dir=root) as td:
            sub=Path(td)
            for part in INPUT_DIRS:shutil.copytree(root/part,sub/part,ignore=shutil.ignore_patterns('__pycache__'))
            cfg=read(root/'config.json')
            plan=read(sub/'sims_file'/'mc_plan.json')
            spec=next(s for s in plan['stages'] if s['id']==matrix['stageId'])
            if not spec.get('bulk_reference') or len(plan['stages'])!=1:raise RuntimeError('GC matrix must be standalone')
            spec['temperature_K']=condition['temperature_K']
            spec['bulk_reference'].update(concentration=condition['concentration'],unit=condition['unit'])
            report=condition_report(prepared_evidence(sub,spec,cfg['design']),spec)
            cfg_stage=cfg['design']['protocol'][int(matrix['stageId'])-1]
            cfg_stage['temperature_K']=spec['temperature_K']
            cfg_stage['gc_reservoir'].update(concentration=condition['concentration'],unit=condition['unit'])
            write(sub/'config.json',cfg)
            write(sub/'sims_file'/'mc_plan.json',plan)
            manifest=condition['researchStudy']
            write(sub/'configuration'/'research-study.json',manifest)
            result=sub/'results';result.mkdir()
            write(result/'research-study.json',manifest)
            rc=replica_main(sub,replica=replica)
            (destination/'replicas').mkdir(exist_ok=True)
            src=result/'replicas'/name
            if src.exists():src.rename(destination/'replicas'/name)
            report_status=read(result/('replica-'+name+'-status.json'))
            write(status,{**report_status,'mu_eV':report['mu_eV'],'reference_id':report['reference_id']})
            return rc
    except FileExistsError:raise
    except Exception as error:
        write(status,{'id':name,'status':'failed','returnCode':1,'error':str(error)})
        print(str(error),file=sys.stderr);return 1
    finally:lock.rmdir()

def main(root,index=None):
    root=Path(root).resolve()
    matrix=read(root/'configuration'/'gc-study.json')
    if matrix!=read(root/'results'/'gc-study.json'):raise RuntimeError('GC study manifest mismatch')
    work=list(tasks(matrix))
    ensure_prepared(root,allow_create=index is None and not (os.environ.get("SLURM_JOB_ID") or os.environ.get("PBS_JOBID")))
    if index is not None:
        if not 1<=index<=len(work):raise RuntimeError('GC task index out of range')
        work=[work[index-1]]
    codes=[execute(root,matrix,c,r) for c,r in work]
    return 0 if all(c==0 for c in codes) else 1

def cli():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--replica',type=int)
    try:return main(Path(__file__).resolve().parents[1],parser.parse_args().replica)
    except (OSError,ValueError,RuntimeError) as error:
        print('GC study: '+str(error),file=sys.stderr);return 1
