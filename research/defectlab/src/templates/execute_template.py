"""Run the compiled DefectLab simulation from its package root."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys


BATCH_SCHEMA = 'simsforge.neb-batch.v1'


def launch(root, job, env, rel, extra=''):
    command = job['launch_command'] + f' -log {rel}/initialize.log' + extra
    print(command, flush=True)
    with (root / rel / 'execution.log').open('w', encoding='utf-8') as transcript:
        return subprocess.call(command, shell=True, cwd=root, env=env,
                               stdout=transcript, stderr=subprocess.STDOUT)


def batch(root, job, env, manifest):
    """Run one independent replica job at a time using the same MPI ranks."""
    from neb_report import run_report

    paths = manifest['paths']
    if not 2 <= len(paths) <= 80 or len({p['id'] for p in paths}) != len(paths):
        raise ValueError('Invalid NEB batch selection.')
    rows = []
    for i, p in enumerate(paths, 1):
        pid = p['id']
        slot = f'{i:03}'
        directory = f'neb-paths/{slot}-{pid}'
        plan = p['plan']
        if (not re.fullmatch(r'[A-Za-z0-9_-]{1,64}', pid)
                or p['directory'] != directory or p['slot'] != slot
                or plan['schema'] != 'simsforge.neb.v1' or plan['path_id'] != pid
                or plan['image_count'] != manifest['image_count']):
            raise ValueError('Invalid NEB batch path or common settings.')
        rows.append(dict(id=pid, label=p['label'], directory=directory,
                         status='pending', returnCode=None,
                         family=plan.get('family'), region=plan.get('region')))
    doc = dict(schema='simsforge.neb-batch-results.v1',
               imageCount=manifest['image_count'], paths=rows)
    dest = root / 'results' / 'neb-batch.json'

    def record():
        tmp = dest.with_suffix('.tmp')
        tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n', encoding='utf-8')
        tmp.replace(dest)

    record()
    accepted = 0
    for index, (p, row) in enumerate(zip(paths, rows), 1):
        print(f"NEB path {index}/{len(paths)}: {row['label']}", flush=True)
        rel = 'results/' + row['directory']
        out = root / rel
        row['status'] = 'running'
        record()
        try:
            out.mkdir(parents=True)
            code = launch(root, job, env, rel,
                          f" -pscreen none -var sfnebslot {p['slot']} -var sfnebout {rel}")
            row['returnCode'] = code
            if code:
                raise ValueError(f'LAMMPS exited with status {code}; see execution.log.')
            report = run_report(root, p['plan'], results=out)
            row['status'] = 'completed'
            accepted += bool(report['converged'])
        except (OSError, ValueError, IndexError, KeyError, StopIteration) as err:
            row['status'] = 'failed'
            row['error'] = str(err).replace(str(root) + os.sep, '')
            print(f"NEB path {row['id']}: {row['error']}", file=sys.stderr, flush=True)
        record()
    print(f'{accepted}/{len(paths)} paths passed validation. Open the results folder in Analyze Results.')
    return 0 if accepted == len(paths) else 2


def main():
    root = Path(__file__).resolve().parent
    job = json.loads((root / 'config.json').read_text(encoding='utf-8'))['job']
    results = root / 'results'
    plan_file = root / 'sims_file' / 'neb_plan.json'
    neb = plan_file.is_file()
    if neb and results.exists() and any(p.name not in {'metadata.json','runtime.json'} for p in results.iterdir()):
        print('Archive or empty results/ before rerunning NEB.', file=sys.stderr)
        return 2
    results.mkdir(exist_ok=True)
    manifest = root / 'configuration' / 'simsforge-project.json'
    if manifest.is_file():
        (results / manifest.name).write_bytes(manifest.read_bytes())
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(job['threads_per_process'])
    plan = json.loads(plan_file.read_text(encoding='utf-8')) if neb else None
    if plan and plan.get('schema') == BATCH_SCHEMA:
        return batch(root, job, env, plan)
    code = launch(root, job, env, 'results', ' -pscreen none' if neb else '')
    if code or not neb:
        if code and neb:
            print('LAMMPS failed; see results/execution.log and the replica logs.', file=sys.stderr)
        return code
    from neb_report import run_report
    try:
        report = run_report(root, plan)
    except (OSError, ValueError, IndexError, KeyError, StopIteration) as err:
        print(f'NEB report incomplete: {err}. See results/execution.log.', file=sys.stderr)
        return 2
    print('See results/neb_summary.json and results/neb_profile.csv.')
    return 0 if report['converged'] else 2


if __name__ == '__main__':
    sys.exit(main())
