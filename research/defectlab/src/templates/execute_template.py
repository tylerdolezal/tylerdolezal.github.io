"""Run the compiled DefectLab simulation from its package root."""
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    job = json.loads((root / 'config.json').read_text(encoding='utf-8'))['job']
    (root / 'results').mkdir(exist_ok=True)
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(job['threads_per_process'])
    command = job['launch_command'] + ' -log results/initialize.log'
    print(command, flush=True)
    return subprocess.call(command, shell=True, cwd=root, env=env)


if __name__ == '__main__':
    sys.exit(main())
