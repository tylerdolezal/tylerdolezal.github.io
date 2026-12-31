"""Run explicit research-study replicas from untouched input copies."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

STUDY_SCHEMA = 'simsforge.research-study.v1'
STATUS_SCHEMA = 'simsforge.replica-status.v1'
MAX_SEED = 2147483647
MC_KINDS = {'canonical_swap', 'fixed_site_gcmc', 'sgc_transmute', 'hybrid_sgc_gcmc', 'hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc'}
INPUT_DIRS = ('configuration', 'potentials', 'sims_file', 'mc')


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write(path, payload):
    tmp = path.with_suffix(path.suffix + '.tmp')
    with tmp.open('x', encoding='utf-8') as f:
        json.dump(payload, f, indent=2, allow_nan=False)
        f.write('\n')
    tmp.replace(path)


def stage_seeds(plan, replicas):
    """Allocate distinct explicit seeds even when user base seeds are adjacent."""
    stages = plan.get('stages')
    if plan.get('schema') != 'simsforge.mc-plan.v1' or not isinstance(stages, list):
        raise RuntimeError('Invalid compiled MC plan.')
    ids = set()
    mc = []
    for stage in stages:
        id_ = stage.get('id', '')
        if not isinstance(id_, str) or not re.fullmatch(r'[0-9]{3,}', id_) or id_ in ids:
            raise RuntimeError('Invalid or duplicate compiled stage ID.')
        ids.add(id_)
        if stage.get('kind') in MC_KINDS:
            mc.append(id_)
        elif stage.get('kind') != 'lammps_input' or not re.fullmatch(r'sims_file/'+id_+r'_[a-z_]+\.in', stage.get('file','')):
            raise RuntimeError('Unsupported replica stage.')
    if not mc:
        raise RuntimeError('Independent replicas require at least one MC stage.')
    reserved = {r['seed'] for r in replicas}
    for r in replicas:
        current = {mc[0]: r['seed']}
        for j, stage_id in enumerate(mc[1:], 1):
            candidate = (r['seed'] - 1 + 104729 * j) % MAX_SEED + 1
            while candidate in reserved:
                candidate = candidate % MAX_SEED + 1
            current[stage_id] = candidate
            reserved.add(candidate)
        r['stageSeeds'] = current
        native = {}
        for stage in stages:
            if stage.get('kind') == 'lammps_input':
                candidate = (r['seed'] + 104729 * (len(native)+len(mc)+1)) % 900000000 + 1
                while candidate in reserved:
                    candidate = candidate % 900000000 + 1
                reserved.add(candidate)
                native[stage['id']] = candidate
        r['nativeSeeds'] = native
    return replicas


def initial_status(study, plan):
    rows = study.get('replicas')
    export_id = study.get('exportId')
    if (study.get('schema') != STUDY_SCHEMA or not isinstance(export_id, str)
            or not re.fullmatch(r'[A-Za-z0-9_-]{1,120}', export_id)
            or not isinstance(rows, list) or not 1 <= len(rows) <= 20):
        raise RuntimeError('Invalid research-study manifest.')
    status = []
    seen = set()
    for i, item in enumerate(rows, 1):
        id_ = f'R{i:02}'
        if not isinstance(item, dict) or item.get('id') != id_:
            raise RuntimeError('Invalid research-study replica ID.')
        seed = item.get('seed')
        if type(seed) is not int or not 1 <= seed <= MAX_SEED or seed in seen:
            raise RuntimeError('Replica seeds must be distinct positive 32-bit integers.')
        seen.add(seed)
        status.append({'id': id_, 'seed': seed, 'directory': f'replicas/{id_}', 'status': 'pending'})
    return {'schema': STATUS_SCHEMA, 'exportId': export_id, 'replicas': stage_seeds(plan, status)}


from .launcher import driver_command

def run_replica(root, plan, row):
    # A fresh process isolates LAMMPS state/working directory. The temporary
    # directory is placed under the job root so moving results is atomic.
    with tempfile.TemporaryDirectory(prefix='.simsforge-replica-', dir=root) as temporary:
        sub = Path(temporary)
        for part in INPUT_DIRS:
            shutil.copytree(root / part, sub / part, ignore=shutil.ignore_patterns('__pycache__'))
        shutil.copyfile(root / 'config.json', sub / 'config.json')
        stages = [{**stage, 'seed': row['stageSeeds'][stage['id']]} if stage['id'] in row['stageSeeds']
                  else stage for stage in plan['stages']]
        plan_path = sub / 'sims_file' / 'mc_plan.json'
        plan_path.write_text(json.dumps({**plan, 'stages': stages}, indent=2) + '\n', encoding='utf-8')
        for stage in stages:
            if stage['id'] in row['nativeSeeds']:
                path = sub / stage['file']
                code = path.read_text()
                seed = str(row['nativeSeeds'][stage['id']])
                code = re.sub(r'(?m)^(\s*velocity\s+\S+\s+create\s+\S+\s+)\d+', lambda m: m[1]+seed, code)
                code = re.sub(r'(?m)^(\s*fix\s+\S+\s+\S+\s+langevin\s+\S+\s+\S+\s+\S+\s+)\d+', lambda m: m[1]+seed, code)
                path.write_text(code)
        child_results = sub / 'results'
        child_results.mkdir()
        # Do not let a repeatedly failing replica flood the outer scheduler log.
        with (child_results / 'driver.log').open('w', encoding='utf-8') as log:
            proc = subprocess.run(driver_command(sub),
                                  cwd=sub, stdout=log, stderr=subprocess.STDOUT, check=False)
        dest = root / 'results' / row['directory']
        if dest.exists():
            raise RuntimeError('Replica output already exists.')
        (child_results/'execution.json').write_text(json.dumps({**row,'returnCode':proc.returncode,'status':'complete' if proc.returncode==0 else 'failed'},indent=2)+'\n')
        child_results.replace(dest)
        if proc.returncode == 0 and not (dest / 'mc_run.json').is_file():
            raise RuntimeError('The simulation exited without a complete MC results manifest.')
        return proc.returncode


def main(root=None, replica=None):
    root = Path(root or Path(__file__).resolve().parents[1]).resolve()
    for name in ('OMPI_COMM_WORLD_SIZE', 'PMI_SIZE', 'PMIX_SIZE', 'MV2_COMM_WORLD_SIZE'):
        if os.environ.get(name, '').isdigit() and int(os.environ[name]) > 1:
            raise RuntimeError('Launch the replica study directly with one process, not under a multi-rank MPI launcher.')
    results = root / 'results'
    results.mkdir(exist_ok=True)
    status_path = results / 'replica-status.json'
    if replica is None and (status_path.exists() or (results / 'replicas').exists() or status_path.with_suffix('.json.tmp').exists()):
        raise RuntimeError('Replica results already exist. Start a fresh extraction for a new run.')
    manifest = root / 'configuration' / 'research-study.json'
    study = read(manifest)
    plan = read(root / 'sims_file' / 'mc_plan.json')
    state = initial_status(study, plan)
    if any(s.get('bulk_reference') for s in plan['stages']):
        from .gc_reference import ensure_prepared
        ensure_prepared(root,allow_create=replica is None and not (os.environ.get("SLURM_JOB_ID") or os.environ.get("PBS_JOBID")))
    results_manifest = results / 'research-study.json'
    if results_manifest.exists():
        if read(results_manifest) != study:
            raise RuntimeError('The results manifest does not match the job configuration.')
    else:
        if replica is not None:
            raise RuntimeError('Array execution requires the packaged results manifest.')
        shutil.copyfile(manifest, results_manifest)
    if replica is not None:
        if not 1 <= replica <= len(state['replicas']):
            raise ValueError('Replica index out of range.')
        if status_path.exists():
            raise RuntimeError('Sequential results already exist; use a fresh package.')
        (results / 'replicas').mkdir(exist_ok=True)
        row = state['replicas'][replica-1]
        lock = results / ('replica-'+row['id']+'.lock')
        lock.mkdir()
        try:
            if (results / row['directory']).exists():
                raise FileExistsError('Replica output already exists; archive it before retrying.')
            row['returnCode'] = run_replica(root, plan, row)
            row['status'] = 'complete' if row['returnCode'] == 0 else 'failed'
        except FileExistsError:
            raise
        except (OSError, ValueError, RuntimeError) as error:
            row.update(status='failed', error=str(error))
        finally:
            try:
                if row['status'] != 'pending':
                    write(results / ('replica-'+row['id']+'-status.json'), {**row, 'exportId': state['exportId']})
            finally:
                lock.rmdir()
        return 0 if row['status']=='complete' else 1
    (results / 'replicas').mkdir()
    write(status_path, state)
    for row in state['replicas']:
        row['status'] = 'running'
        write(status_path, state)
        print('Running research replica', row['id'], 'with seed', row['seed'], flush=True)
        try:
            row['returnCode'] = run_replica(root, plan, row)
            row['status'] = 'complete' if row['returnCode'] == 0 else 'failed'
        except (OSError, ValueError, RuntimeError) as error:
            row.update(status='failed', error=str(error))
        write(status_path, state)
    return 0 if all(r['status'] == 'complete' for r in state['replicas']) else 1


def cli():
    try:
        import argparse
        parser = argparse.ArgumentParser()
        parser.add_argument("--replica", type=int)
        args = parser.parse_args()
        return main(replica=args.replica)
    except (OSError, RuntimeError, ValueError) as error:
        print('SimsForge replica runner error: ' + str(error), file=sys.stderr)
        return 1
