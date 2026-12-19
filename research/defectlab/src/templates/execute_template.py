"""Run the compiled DefectLab simulation from its package root."""
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    job = json.loads((root / 'config.json').read_text(encoding='utf-8'))['job']
    results = root / 'results'
    plan_file = root / 'sims_file' / 'neb_plan.json'
    neb = plan_file.is_file()
    if neb and results.exists() and any(results.iterdir()):
        print('Archive or empty results/ before rerunning NEB.', file=sys.stderr)
        return 2
    results.mkdir(exist_ok=True)
    manifest = root / 'configuration' / 'simsforge-project.json'
    if manifest.is_file():
        (results / manifest.name).write_bytes(manifest.read_bytes())
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(job['threads_per_process'])
    command = job['launch_command'] + ' -log results/initialize.log' + (' -pscreen none' if neb else '')
    print(command, flush=True)
    with (root / "results" / "execution.log").open("w", encoding="utf-8") as transcript:
        code = subprocess.call(command, shell=True, cwd=root, env=env, stdout=transcript, stderr=subprocess.STDOUT)
    if code or not neb:
        if code and neb:
            print('LAMMPS failed; see results/execution.log and the replica logs.', file=sys.stderr)
        return code
    from neb_report import run_report
    try:
        report = run_report(root, json.loads(plan_file.read_text(encoding='utf-8')))
    except (OSError, ValueError, IndexError, KeyError, StopIteration) as err:
        print(f'NEB report incomplete: {err}. See results/execution.log.', file=sys.stderr)
        return 2
    print('See results/neb_summary.json and results/neb_profile.csv.')
    return 0 if report['converged'] else 2


if __name__ == '__main__':
    sys.exit(main())
