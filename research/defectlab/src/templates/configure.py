"""User-local simsForge environment setup and isolated runtime checks."""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
BASE = Path.home() / '.simsforge'

def job_config():
    return json.loads((ROOT / 'config.json').read_text())['job']

def profile_path(name):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', name):
        raise ValueError('Invalid profile name')
    return BASE / 'profiles' / name / 'environment.sh'

def run(cmd, timeout=90, **kwargs):
    return subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout, **kwargs)

def ranks(job):
    return int(job.get('nodes', 1)) * int(job.get('mpi_processes_per_node', 1))

PROBE = '''import json, sys
import numpy
n = int(sys.argv[1])
comm = None
if n > 1:
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    assert comm.size == n, (comm.size, n)
from lammps import lammps
lmp = lammps(cmdargs=['-log','none','-screen','none'], **({'comm':comm} if comm is not None else {}))
try:
    for cmd in ['units lj','atom_style atomic','lattice fcc 0.8442','region box block 0 3 0 3 0 3','create_box 1 box','create_atoms 1 box','mass 1 1','pair_style lj/cut 2.5','pair_coeff 1 1 1 1','run 0']:
        lmp.command(cmd)
    import math
    assert math.isfinite(lmp.get_thermo('pe'))
    if comm is None or comm.rank == 0: print('SIMSFORGE_PROBE_OK', lmp.version(), n, flush=True)
finally:
    lmp.close()
'''

def check(compute=False):
    job = job_config()
    mc = (ROOT / 'sims_file/mc_plan.json').is_file()
    n = ranks(job)
    errors, notes = [], []
    for rel in ['configuration/structure.data', 'sims_file/main.in']:
        if not (ROOT / rel).is_file(): errors.append('Missing '+rel)
    config = json.loads((ROOT / 'config.json').read_text())
    for name in config.get('design', {}).get('potential', {}).get('manual', {}).get('files', []):
        if not (ROOT / 'potentials' / name).is_file(): errors.append('Missing potential '+name)
    if shutil.disk_usage(ROOT).free < 100 * 1024**2: errors.append('Less than 100 MiB free on package filesystem')
    if compute and os.environ.get('SLURM_NTASKS') and int(os.environ['SLURM_NTASKS']) != n:
        errors.append('Slurm task allocation differs from exported rank count')
    if compute and os.environ.get('PBS_NODEFILE'):
        slots = len(Path(os.environ['PBS_NODEFILE']).read_text().splitlines())
        if slots != n: errors.append('PBS slot allocation differs from exported rank count')
    if mc:
        launcher = job.get('mc_mpi_launcher') or 'mpirun -np {ranks}'
        prefix = shlex.split(launcher.replace('{ranks}', str(n))) if job.get('environment') == 'hpc' or n > 1 else []
        if prefix and not shutil.which(prefix[0]): errors.append('MPI launcher not found: '+prefix[0])
        if not errors:
            cmd = prefix + [sys.executable, '-c', PROBE, str(n)] if compute else [sys.executable, '-c', 'import numpy, lammps; '+('from mpi4py import MPI; ' if n > 1 else '')+'print(lammps.__file__)']
            try:
                p = run(cmd, timeout=120)
                if p.returncode or (compute and 'SIMSFORGE_PROBE_OK' not in p.stdout): errors.append('LAMMPS/Python probe failed:\n'+p.stdout[-6000:])
                else: notes.append(p.stdout.strip())
            except (OSError, subprocess.TimeoutExpired) as e: errors.append(str(e))
    else:
        # Native launch commands are trusted user shell code; do not execute on login nodes.
        tokens = shlex.split(job.get('launch_command', ''))
        if not tokens or not shutil.which(tokens[0]): errors.append('Native launch executable not found')
        notes.append('Native LAMMPS package/style compatibility is not yet smoke-tested.')
    report = dict(ok=not errors, compute=compute, requested_ranks=n, python=sys.executable, lammps=shutil.which('lmp'), errors=errors, notes=notes)
    print(json.dumps(report, indent=2), flush=True)
    return report

def configure(args):
    path = profile_path(args.profile)
    if path.exists() and not args.replace:
        raise ValueError('Profile already exists; use --replace to update it')
    if args.import_env:
        setup = 'source '+shlex.quote(str(Path(args.import_env).expanduser().resolve(strict=True)))
    else:
        setup = job_config().get('environment_setup', '')
    if args.module:
        setup += '\n'+'\n'.join('module load '+shlex.quote(m) for m in args.module)
    if args.wrapper_tag:
        if os.environ.get('SLURM_JOB_ID') or os.environ.get('PBS_JOBID'):
            raise ValueError('Install dependencies outside scheduled jobs')
        # Explicit opt-in only; never download inside a compute job.
        tag = args.wrapper_tag
        if not re.fullmatch(r'(?:stable|patch)_[A-Za-z0-9_]+', tag):
            raise ValueError('Supply an official LAMMPS release tag, e.g. stable_2Aug2023_update3')
        dest = BASE / 'dependencies' / tag
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not (dest / 'python/lammps/__init__.py').is_file():
            with tempfile.TemporaryDirectory(dir=dest.parent) as td:
                clone = Path(td) / 'source'
                for cmd in [['git','clone','--depth','1','--filter=blob:none','--sparse','--branch',tag,'https://github.com/lammps/lammps.git',str(clone)], ['git','-C',str(clone),'sparse-checkout','set','python']]:
                    result = run(cmd, timeout=600)
                    if result.returncode: raise ValueError(result.stdout)
                if dest.exists(): raise ValueError('Dependency directory already exists but is incomplete: '+str(dest))
                clone.rename(dest)
        setup += '\nexport PYTHONPATH='+shlex.quote(str(dest/'python'))+':"${PYTHONPATH:-}"\n'
        setup += 'SF_LMP_ROOT="$(dirname "$(dirname "$(command -v lmp)")")"\nexport LD_LIBRARY_PATH="$SF_LMP_ROOT/lib64:$SF_LMP_ROOT/lib:${LD_LIBRARY_PATH:-}"\n'
    # Test setup in a separate shell; preserve existing profile on failure.
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as f:
        temp = Path(f.name)
        f.write('# simsForge user environment\n'+setup+'\n')
    try:
        p = run(['bash','-lc','set -e; source "$1"; command -v python3; python3 "$2" --check', 'simsforge', str(temp), str(ROOT/'configure.py')], timeout=180)
        print(p.stdout)
        if p.returncode: raise ValueError('Profile validation failed; existing profile unchanged. Load compatible modules or import a working environment script.')
        temp.replace(path)
        print('Saved '+str(path))
    finally:
        temp.unlink(missing_ok=True)
    return 0

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Login-safe dependency check in current environment')
    parser.add_argument('--compute', action='store_true', help='Run isolated MPI/LAMMPS smoke test inside allocation')
    parser.add_argument('--profile', default='default')
    parser.add_argument('--import-env')
    parser.add_argument('--module', action='append')
    parser.add_argument('--wrapper-tag', help='Explicitly download matching official LAMMPS Python wrapper (login node only)')
    parser.add_argument('--replace', action='store_true')
    args = parser.parse_args()
    try:
        if args.check or args.compute: return 0 if check(args.compute)['ok'] else 1
        return configure(args)
    except (OSError, ValueError, subprocess.TimeoutExpired) as e:
        print('simsForge configuration: '+str(e), file=sys.stderr)
        return 1

if __name__ == '__main__':
    sys.exit(main())
