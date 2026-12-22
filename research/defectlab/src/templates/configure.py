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

def uses_python():
    return (ROOT/'sims_file/mc_plan.json').is_file() or job_config().get('execution_interface') == 'python'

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
    mc = uses_python()
    n = ranks(job)
    errors, notes = [], []
    for rel in ['configuration/structure.data', 'sims_file/main.in']:
        if not (ROOT / rel).is_file(): errors.append('Missing '+rel)
    comparison = ROOT/'configuration/energy-comparison.json'
    if comparison.is_file():
        try:
            cases = json.loads(comparison.read_text())['cases']
            if not 2 <= len(cases) <= 80: raise ValueError('Invalid comparison case count')
            for i, case in enumerate(cases, 1):
                cid = f'C{i:03}'
                if case['id'] != cid: raise ValueError('Invalid comparison ID')
                for rel in ['configuration/comparison/'+cid+'.data','sims_file/comparison_'+cid+'.in']:
                    if not (ROOT/rel).is_file(): errors.append('Missing '+rel)
        except (OSError, ValueError, KeyError, TypeError) as e:
            errors.append('Invalid energy comparison manifest: '+str(e))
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

# Runtime manager: HPC only, separate preparation allocation; never build in replicas.
BUILD_TAG = 'stable_22Jul2025_update3'
BUILD_PACKAGES = ('MANYBODY','MEAM','KSPACE','MOLECULE','RIGID','EXTRA-FIX',
                  'EXTRA-DUMP','EXTRA-COMPUTE','EXTRA-PAIR','ML-PACE','ML-SNAP','ML-IAP','REPLICA')
PAIR_PACKAGE = {'eam':'MANYBODY','eam/alloy':'MANYBODY','eam/fs':'MANYBODY',
                'adp':'MANYBODY','meam':'MEAM','pace':'ML-PACE','snap':'ML-SNAP',
                'mliap':'ML-IAP'}
JOB_ENV = ROOT / '.simsforge-runtime.env'
POLICY = BASE / 'build-policy.json'

def atomic_text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as f:
        f.write(content)
        tmp = Path(f.name)
    tmp.replace(path)

def read_policy():
    return json.loads(POLICY.read_text()) if POLICY.is_file() else {}

def approve_build(args):
    if args.allow_build and args.revoke_build: raise ValueError('Choose allow or revoke, not both.')
    policy = read_policy()
    if args.allow_build or args.revoke_build:
        policy['allow_build'] = not args.revoke_build
    else:
        policy.setdefault('allow_build', True)
    if args.source:
        source = Path(args.source).expanduser().resolve(strict=True)
        if not (source/'cmake/CMakeLists.txt').is_file() or not (source/'src/lammps.cpp').is_file():
            raise ValueError('Supply a full, trusted LAMMPS source directory (not a Python-wrapper-only clone).')
        policy['source'] = str(source)
    atomic_text(POLICY, json.dumps(policy, indent=2)+'\n')
    print('User-local build permission: '+str(policy['allow_build']))

def requirements():
    config = json.loads((ROOT/'config.json').read_text())
    style = config['design']['potential']['manual']['pair_style']
    if style not in PAIR_PACKAGE:
        raise ValueError('Runtime manager does not recognize pair style '+style)
    packages = {PAIR_PACKAGE[style]}
    if (ROOT/'sims_file/neb_plan.json').is_file(): packages.add('REPLICA')
    return style, packages

def actual_probe():
    # Exact exported structure and potential, without executing any production stages.
    job = job_config()
    style, required = requirements()
    mc = (ROOT/'sims_file/mc_plan.json').is_file()
    n = ranks(job)
    config = json.loads((ROOT/'config.json').read_text())
    boundary = config['design']['structure']['boundary']
    if len(boundary) != 3 or any(b not in ('p','f','s','m') for b in boundary):
        raise ValueError('Invalid boundary conditions')
    cmds = ['units metal','dimension 3','boundary '+' '.join(boundary),
            'atom_style atomic','read_data configuration/structure.data',
            'include sims_file/potential.mod','run 0']
    comparison = ROOT/'configuration/energy-comparison.json'
    if comparison.is_file():
        cases = json.loads(comparison.read_text())['cases']
        if mc or not 2 <= len(cases) <= 80:
            raise ValueError('Invalid comparison preflight.')
        probe = []
        for i, case in enumerate(cases, 1):
            cid = f'C{i:03}'
            if case['id'] != cid:
                raise ValueError('Invalid comparison case ID.')
            if i > 1: probe.append('clear')
            bc = case.get('boundary', boundary)
            if len(bc) != 3 or any(b not in ('p','f','s','m') for b in bc):
                raise ValueError('Invalid comparison boundary.')
            probe.extend('boundary '+' '.join(bc) if c.startswith('boundary ') else c.replace('configuration/structure.data','configuration/comparison/'+cid+'.data') for c in cmds)
        cmds = probe
    if uses_python():
        prefix = shlex.split((job.get('mc_mpi_launcher') or 'mpirun -np {ranks}').replace('{ranks}',str(n))) if job.get('environment')=='hpc' or n>1 else []
        code = '''import json, math, sys, numpy
n=int(sys.argv[1])
comm=None
if n>1:
    from mpi4py import MPI
    comm=MPI.COMM_WORLD
    assert comm.size==n
from lammps import lammps
flags=json.loads(sys.argv[4])
lmp=lammps(cmdargs=['-log','none','-screen','none',*flags], **({'comm':comm} if comm is not None else {}))
try:
    for p in json.loads(sys.argv[2]):
        assert lmp.has_package(p), 'Missing LAMMPS package '+p
        if comm is None or comm.rank==0: print('[PASS] Package '+p,flush=True)
    assert lmp.has_style('pair',sys.argv[5]), 'Missing pair style '+sys.argv[5]
    if comm is None or comm.rank==0:
        print('[PASS] Python wrapper; MPI ranks:',n,flush=True)
        print('[PASS] Pair style:',sys.argv[5],flush=True)
        print('SIMSFORGE_PACKAGE_INVENTORY '+json.dumps(sorted(lmp.installed_packages)),flush=True)
    if comm is None or comm.rank==0: print('SIMSFORGE_CAPABILITIES_OK',flush=True)
    for c in json.loads(sys.argv[3]):
        lmp.command(c)
        if c=='run 0':
            assert math.isfinite(lmp.get_thermo('pe'))
            if comm is None or comm.rank==0: print('[PASS] Actual structure/potential energy evaluation',flush=True)
    if comm is None or comm.rank==0:
        print('SIMSFORGE_RUNTIME_OK',lmp.version(),n,flush=True)
finally:
    lmp.close()
'''
        cmd=prefix+[sys.executable,'-c',code,str(n),json.dumps(sorted(required)),json.dumps(cmds),json.dumps(['-partition',f'{n}x1','-plog','none','-pscreen','none'] if 'REPLICA' in required else []),style]
        if prefix and not shutil.which(prefix[0]):
            raise ValueError('MPI launcher '+prefix[0]+' is not on PATH in this candidate environment; continuing runtime discovery.')
        print('Runtime probe: '+str(shutil.which(prefix[0]) if prefix else sys.executable)+'; Python: '+sys.executable,flush=True)
        p=run(cmd,timeout=600,cwd=ROOT)
    else:
        # Keep the user's native launcher and flags, except the NEB partition split.
        command=job['launch_command']
        command=re.sub(r'\s+-partition\s+\d+x1(?=\s|$)','',command)
        if not command.endswith(' -in sims_file/main.in'):
            raise ValueError('Unrecognized native command; configure a normal LAMMPS launcher.')
        command=command[:-len(' -in sims_file/main.in')]
        # Require the REPLICA package for NEB via a separate command check.
        guards=['if "$(is_available(pair,'+style+')) == 0" then "quit 2"']
        if 'REPLICA' in required: guards.append('if "$(is_available(command,neb)) == 0" then "quit 2"')
        cmds=guards+['print SIMSFORGE_CAPABILITIES_OK']+cmds
        with tempfile.NamedTemporaryFile(mode='w',dir=ROOT,suffix='.in') as f:
            f.write('\n'.join(cmds+['print SIMSFORGE_RUNTIME_OK'])+'\n')
            f.flush()
            p=run(['bash','-c',command+' -in '+shlex.quote(f.name)+' -log none'],timeout=600,cwd=ROOT)
    print(p.stdout[-10000:],flush=True)
    return p.returncode==0 and 'SIMSFORGE_RUNTIME_OK' in p.stdout

LAST_INVENTORY = None

def probe_env(path):
    global LAST_INVENTORY
    LAST_INVENTORY = None
    print('Runtime candidate: '+str(path),flush=True)
    # Source trusted user or simsForge generated environment in a subprocess.
    command='set -e; source "$1"; python3 "$2" --probe-runtime'
    result=run(['bash','-c',command,'simsforge',str(path),str(ROOT/'configure.py')],timeout=660,cwd=ROOT)
    print(result.stdout[-10000:],flush=True)
    with (ROOT/'runtime-preflight.log').open('a') as f:
        f.write('Environment: '+str(path)+'\n'+result.stdout+'\n')
    match=re.search(r'^SIMSFORGE_PACKAGE_INVENTORY (.+)(r'^SIMSFORGE_CAPABILITIES_OK\s*$',result.stdout,re.M):
        raise ValueError('LAMMPS capabilities are present but the actual structure/potential probe failed. Inspect runtime-preflight.log; a rebuild is not automatically justified.')
    return result.returncode==0

def setup_text(job):
    bootstrap=ROOT/'bootstrap.sh'
    # Embed initialization functions in the saved environment, so it does not depend
    # on the original simulation directory continuing to exist.
    init=bootstrap.read_text()+'\nsf_init_modules || true\n' if bootstrap.is_file() else ''
    if os.environ.get('SF_BOOTSTRAP_SAVED')=='1' and (BASE/'simsForge.env').is_file():
        init=(BASE/'simsForge.env').read_text()+'\n'+init
    if job.get('system_profile'):
        user='source '+shlex.quote(str(profile_path(job['system_profile'])))+'\n'
    else:
        user=job.get('environment_setup','')+'\n'
    modules=os.environ.get('SF_BOOTSTRAP_MODULES',os.environ.get('SF_BOOTSTRAP_MODULE','')).split()
    if not job.get('system_profile') and not job.get('environment_setup'):
        # Persist the site modules already inherited from the submission environment.
        modules=list(dict.fromkeys([m for m in os.environ.get('LOADEDMODULES','').split(':') if m]+modules))
    for module in modules:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.+/-]*',module):
            raise ValueError('Invalid bootstrapped module name')
        user+='\nmodule load '+shlex.quote(module)+'\n'
    return init+user

def publish_runtime(env, kind, extra=None):
    content=env.read_text()
    atomic_text(JOB_ENV,content)
    style,packages=requirements()
    doc=dict(schema='simsforge.runtime.v1',kind=kind,pair_style=style,
             required_packages=sorted(packages),mpi_ranks=ranks(job_config()),**(extra or {}))
    atomic_text(ROOT/'results/runtime.json',json.dumps(doc,indent=2)+'\n')
    print('Runtime verified for '+style,flush=True)
    decision='BUILD' if kind=='managed' else 'REUSE'
    message='Runtime decision: '+decision+'; source: '+str(env)+'; kind: '+kind
    print(message,flush=True)
    with (ROOT/'runtime-preflight.log').open('a') as f: f.write(message+'\n')

def installed_package_inventory(output):
    """Read the advertised package section only, not arbitrary help text."""
    section=re.search(r'(?im)^\s*Installed packages\s*:\s*$',output)
    if not section:
        return None
    lines=output[section.end():].lstrip().splitlines()
    tokens=[]
    for line in lines:
        if not line.strip() or line.lstrip().startswith(('List of','Individual','*')):
            break
        tokens.extend(line.split())
    return sorted(set(t for t in tokens if re.fullmatch(r'[A-Z][A-Z0-9-]*',t)))

def verify_managed_install(dest, packages=BUILD_PACKAGES, source_commit=None, recovered=False):
    """Verify an installed managed build. Missing optional packages do not block
    a job whose actual LAMMPS energy probe succeeds."""
    prefix=dest/'install'
    env=dest/'environment.sh'
    log=dest/'build.log'
    if not ((prefix/'bin/lmp').is_file() and (dest/'python/lammps/__init__.py').is_file() and env.is_file()):
        return False
    if not probe_env(env):
        print('Managed installation failed the actual job probe: '+str(dest),flush=True)
        return False
    inventory=LAST_INVENTORY
    if inventory is not None:
        missing=sorted(set(packages)-set(inventory))
        if missing:
            print('Optional managed packages missing: '+', '.join(missing),flush=True)
    if source_commit is None and (dest/'source/.git').exists():
        try:
            commit=run(['git','-C',str(dest/'source'),'rev-parse','HEAD']).stdout.strip()
            if re.fullmatch('[0-9a-f]{40}',commit): source_commit=commit
        except (OSError,subprocess.TimeoutExpired):
            pass
    info=dict(source_commit=source_commit,build_packages_requested=list(packages),
              build_packages=inventory or [],package_inventory_verified=inventory is not None,
              runtime_id=dest.name,build_log=str(log),recovered=recovered)
    atomic_text(dest/'verified.json',json.dumps(info,indent=2)+'\n')
    publish_runtime(env,'managed-recovered' if recovered else 'managed',info)
    atomic_text(BASE/'simsForge.env',env.read_text())
    return True

def build_runtime(policy, setup):
    # Only a separately scheduled preparation job may compile. No sudo, no pip/global changes.
    if not (os.environ.get('SLURM_JOB_ID') or os.environ.get('PBS_JOBID')):
        raise ValueError('Run managed builds in a site-approved preparation allocation.')
    if not policy.get('allow_build', True):
        raise ValueError('No compatible runtime; automatic user-local builds have been disabled by your local policy. To re-enable them, run python3 configure.py --allow-build.')
    for tool in ('cmake','mpicc','mpicxx'):
        if not shutil.which(tool): raise ValueError('Build needs '+tool+'; load site compiler/CMake/MPI modules in Job Builder.')
    # Native commands with an absolute executable bypass PATH and cannot use a managed build.
    job=job_config()
    if uses_python():
        launcher=shlex.split(job.get('mc_mpi_launcher') or 'mpirun -np {ranks}')[0]
        if not shutil.which(launcher):
            raise ValueError('Selected MPI build environment cannot locate '+launcher+'; refusing to begin compilation.')
    if not uses_python():
        if not any(t=='lmp' for t in shlex.split(job['launch_command'])):
            raise ValueError('Managed native builds require a PATH-resolved lmp command.')
    print('Runtime decision: BUILD; no compatible existing runtime passed discovery.',flush=True)
    builds=BASE/'runtimes'
    builds.mkdir(parents=True,exist_ok=True,mode=0o700)
    import uuid
    dest=builds/('lammps-'+uuid.uuid4().hex[:12])
    dest.mkdir(mode=0o700)
    log=dest/'build.log'
    src=Path(policy['source']) if policy.get('source') else dest/'source'
    def step(cmd):
        print('Runtime build: '+shlex.join(cmd),flush=True)
        with log.open('a') as f:
            f.write(shlex.join(cmd)+'\n');f.flush()
            p=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
        if p.returncode: raise ValueError('Build failed; see '+str(log))
    if not policy.get('source'):
        step(['git','clone','--depth','1','--branch',BUILD_TAG,'https://github.com/lammps/lammps.git',str(src)])
    if not (src/'src/lammps.cpp').is_file(): raise ValueError('Full LAMMPS source unavailable: '+str(src))
    source_commit=run(['git','-C',str(src),'rev-parse','HEAD']).stdout.strip()
    if not re.fullmatch('[0-9a-f]{40}',source_commit):
        raise ValueError('Managed build requires a Git LAMMPS source checkout.')
    if run(['git','-C',str(src),'status','--porcelain','--untracked-files=no']).stdout.strip():
        raise ValueError('LAMMPS source has tracked modifications; use a clean trusted checkout.')
    prefix=dest/'install'
    build=dest/'build'
    packages=BUILD_PACKAGES
    # Pass a consistent MPI compiler toolchain and avoid automatically enabling Python-model extras.
    step(['cmake','-S',str(src/'cmake'),'-B',str(build),'-DCMAKE_BUILD_TYPE=Release',
          '-DBUILD_MPI=ON','-DBUILD_SHARED_LIBS=ON','-DMLIAP_ENABLE_PYTHON=OFF',
          '-DCMAKE_C_COMPILER='+shutil.which('mpicc'),'-DCMAKE_CXX_COMPILER='+shutil.which('mpicxx'),
          '-DCMAKE_INSTALL_PREFIX='+str(prefix),*['-DPKG_'+p+'=ON' for p in packages]])
    slots=min(8,max(1,int(os.environ.get('SLURM_CPUS_ON_NODE','1').split('(')[0]) if os.environ.get('SLURM_JOB_ID') else ranks(job)))
    step(['cmake','--build',str(build),'--parallel',str(slots)])
    step(['cmake','--install',str(build)])
    # Put the matching wrapper and library ahead of any site installation.
    if not (prefix/'bin/lmp').is_file() or not (src/'python/lammps/__init__.py').is_file():
        raise ValueError('Managed build missing executable or matching Python package: '+str(log))
    # Snapshot wrapper so future edits of the user's checkout do not change the runtime.
    shutil.copytree(src/'python/lammps',dest/'python/lammps')
    env=dest/'environment.sh'
    atomic_text(env,setup+'\nexport PATH='+shlex.quote(str(prefix/'bin'))+':"$PATH"\n'
                +'export LD_LIBRARY_PATH='+shlex.quote(str(prefix/'lib'))+':'+shlex.quote(str(prefix/'lib64'))+':"${LD_LIBRARY_PATH:-}"\n'
                +'export PYTHONPATH='+shlex.quote(str(dest/'python'))+':"${PYTHONPATH:-}"\n')
    if not verify_managed_install(dest,packages,source_commit):
        raise ValueError('Built runtime failed actual-job smoke test; see '+str(ROOT/'runtime-preflight.log')+' and '+str(log))


def shell_setup(setup, command, timeout=45):
    """Try a candidate in an isolated shell; do not alter the preparation process."""
    with tempfile.NamedTemporaryFile(mode='w',dir=BASE,delete=False) as f:
        f.write(setup)
        path=Path(f.name)
    try:
        try:
            return run(['bash','-c','set -e; source "$1"; '+command,'simsforge',str(path)],timeout=timeout,cwd=ROOT)
        except subprocess.TimeoutExpired:
            return subprocess.CompletedProcess([],124,'Site module command timed out: '+command)
    finally:
        path.unlink(missing_ok=True)

def module_variants(setup, family, limit=2):
    # Discover only names actually exposed by the cluster's module hierarchy.
    yield setup
    listing=shell_setup(setup,'printf "__SF_MODULE_LIST__\\n"; sf_module_names '+family)
    if listing.returncode: return
    names=[n for n in listing.stdout.split('__SF_MODULE_LIST__\n')[-1].splitlines() if re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.+/-]*',n)]
    for name in list(dict.fromkeys(names))[:limit]:
        candidate=setup+'\nmodule load '+shlex.quote(name)+'\n'
        if shell_setup(candidate,'true').returncode==0:
            yield candidate

def python_dependencies(setup):
    job=job_config()
    cmd='sf_python_ready'
    if uses_python():
        imports='import numpy'+('; import mpi4py' if ranks(job)>1 else '')
        cmd+=' && python3 -c '+shlex.quote(imports)
    return shell_setup(setup,cmd).returncode==0

def launcher_ready(setup):
    job=job_config()
    if uses_python():
        token=shlex.split(job.get('mc_mpi_launcher') or 'mpirun -np {ranks}')[0]
    else:
        token=shlex.split(job['launch_command'])[0]
    return shell_setup(setup,'command -v '+shlex.quote(token)+' >/dev/null').returncode==0

def build_tools(setup):
    names=['cmake','mpicc','mpicxx']
    if not read_policy().get('source'): names.append('git')
    return shell_setup(setup,' && '.join('command -v '+name+' >/dev/null' for name in names)).returncode==0

def discover_site_runtime(setup, candidate):
    """Try bounded module combinations with cheap dependency checks before MPI probes.
    Return one build-ready toolchain only if no installed runtime passes."""
    if not (ROOT/'bootstrap.sh').is_file(): return None
    build_setup=None
    seen=set()
    probe_count=0
    valid_python=False
    # Python, compiler and MPI must coexist in the same shell; hierarchy is queried after each load.
    for compiler in module_variants(setup,'compiler',1):
        for py in module_variants(compiler,'python',3):
            for mpi in module_variants(py,'mpi',2):
                if not python_dependencies(mpi): continue
                valid_python=True
                if not launcher_ready(mpi): continue
                if build_setup is None:
                    for cmake in module_variants(mpi,'cmake',1):
                        for git in module_variants(cmake,'git',1):
                            if build_tools(git) and launcher_ready(git) and python_dependencies(git):
                                build_setup=git
                                break
                        if build_setup is not None: break
                for lmp in module_variants(mpi,'lammps',3):
                    if lmp in seen or lmp==setup: continue
                    seen.add(lmp)
                    # Importing the wrapper is safe here; initializing LAMMPS occurs only in the MPI probe.
                    if uses_python():
                        if shell_setup(lmp,'python3 -c "import numpy, lammps"').returncode: continue
                    elif not launcher_ready(lmp): continue
                    if probe_count>=12: return build_setup
                    probe_count+=1
                    atomic_text(candidate,lmp)
                    print('simsForge: testing site module combination '+str(probe_count),flush=True)
                    if probe_env(candidate):
                        import hashlib
                        key=hashlib.sha256(lmp.encode()).hexdigest()[:16]
                        saved=BASE/'site-runtimes'/(key+'.sh')
                        atomic_text(saved,lmp)
                        publish_runtime(saved,'site-modules')
                        atomic_text(BASE/'simsForge.env',lmp)
                        return True
    if not valid_python:
        raise ValueError('No compatible Python environment with required NumPy/mpi4py was discovered. A LAMMPS rebuild alone cannot fix Python dependencies. See runtime-preflight.log; use a site Python module supplying these packages.')
    return build_setup


def prepare_runtime():
    import fcntl
    BASE.mkdir(parents=True,exist_ok=True,mode=0o700)
    # Shared filesystem lock prevents concurrent preparations building duplicate runtimes.
    with (BASE/'runtime.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        job=job_config()
        config=json.loads((ROOT/'config.json').read_text())
        for rel in ['configuration/structure.data','sims_file/potential.mod','sims_file/main.in']+['potentials/'+n for n in config['design']['potential']['manual']['files']]:
            if not (ROOT/rel).is_file(): raise ValueError('Missing package file: '+rel)
        setup=setup_text(job)
        with tempfile.TemporaryDirectory(dir=BASE) as d:
            candidate=Path(d)/'environment.sh'
            atomic_text(candidate,setup)
            # Prefer the explicit working environment; only use saved runtime after it fails.
            if probe_env(candidate):
                publish_runtime(candidate,'existing')
                if not (BASE/'simsForge.env').exists(): atomic_text(BASE/'simsForge.env',setup)
                return
            candidates=sorted((BASE/'runtimes').glob('*/environment.sh'))+sorted((BASE/'site-runtimes').glob('*.sh'))+[BASE/'simsForge.env']
            for env in candidates:
                if not env.is_file(): continue
                if env.parent.parent==BASE/'runtimes' and not (env.parent/'verified.json').is_file(): continue
                if probe_env(env):
                    info=env.parent/'verified.json'
                    details=json.loads(info.read_text()) if info.is_file() else {}
                    if LAST_INVENTORY is not None:
                        details.update(build_packages=LAST_INVENTORY,package_inventory_verified=True)
                        if info.is_file(): atomic_text(info,json.dumps(details,indent=2)+'\n')
                    publish_runtime(env,'saved',details)
                    return
            # A previous preparation may have finished cmake install but failed
            # before writing verified.json (e.g. optional package inventory).
            # Never trust the marker alone: re-probe the exact current job.
            for dest in sorted((BASE/'runtimes').glob('lammps-*')):
                if not dest.is_dir() or (dest/'verified.json').is_file():
                    continue
                if not (dest/'environment.sh').is_file():
                    continue
                print('simsForge: checking previously installed managed runtime '+dest.name,flush=True)
                if verify_managed_install(dest,recovered=True):
                    return
            print('No saved runtime passed; checking site installations before considering compilation.',flush=True)
            selected=discover_site_runtime(setup,candidate)
            if selected is True: return
            if selected is None:
                if (ROOT/'bootstrap.sh').is_file():
                    raise ValueError('No compatible site runtime or complete build toolchain was found. Check runtime-preflight.log and available compiler, MPI, CMake and Git modules.')
                build_runtime(read_policy(),setup)
                return
            # Compile using the exact site toolchain chosen in the isolated search.
            atomic_text(candidate,selected)
            result=subprocess.run(['bash','-c','set -e; source "$1"; python3 "$2" --build-runtime "$1"','simsforge',str(candidate),str(ROOT/'configure.py')],cwd=ROOT)
            if result.returncode: raise ValueError('Managed runtime preparation failed; inspect the preparation output and build log.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Login-safe dependency check in current environment')
    parser.add_argument('--compute', action='store_true', help='Run isolated MPI/LAMMPS smoke test inside allocation')
    parser.add_argument('--profile', default='default')
    parser.add_argument('--import-env')
    parser.add_argument('--module', action='append')
    parser.add_argument('--wrapper-tag', help='Explicitly download matching official LAMMPS Python wrapper (login node only)')
    parser.add_argument('--replace', action='store_true')
    parser.add_argument('--prepare-runtime', action='store_true')
    parser.add_argument('--probe-runtime', action='store_true')
    parser.add_argument('--build-runtime', help=argparse.SUPPRESS)
    parser.add_argument('--allow-build', action='store_true', help='Persist permission for user-local LAMMPS builds')
    parser.add_argument('--revoke-build', action='store_true')
    parser.add_argument('--source', help='Trusted full LAMMPS Git checkout for managed builds')
    args = parser.parse_args()
    try:
        if args.allow_build or args.revoke_build or args.source:
            approve_build(args)
            return 0
        if args.build_runtime:
            build_runtime(read_policy(),Path(args.build_runtime).read_text())
            return 0
        if args.prepare_runtime:
            prepare_runtime()
            return 0
        if args.probe_runtime: return 0 if actual_probe() else 1
        if args.check or args.compute: return 0 if check(args.compute)['ok'] else 1
        return configure(args)
    except (OSError, ValueError, subprocess.TimeoutExpired) as e:
        print('simsForge configuration: '+str(e), file=sys.stderr)
        return 1

if __name__ == '__main__':
    sys.exit(main())
,result.stdout,re.M)
    if match and result.returncode==0:
        LAST_INVENTORY=json.loads(match.group(1))
    print('Runtime candidate result: '+('PASS' if result.returncode==0 else 'FAIL'),flush=True)
    if result.returncode and re.search(r'^SIMSFORGE_CAPABILITIES_OK\s*$',result.stdout,re.M):
        raise ValueError('LAMMPS capabilities are present but the actual structure/potential probe failed. Inspect runtime-preflight.log; a rebuild is not automatically justified.')
    return result.returncode==0

def setup_text(job):
    bootstrap=ROOT/'bootstrap.sh'
    # Embed initialization functions in the saved environment, so it does not depend
    # on the original simulation directory continuing to exist.
    init=bootstrap.read_text()+'\nsf_init_modules || true\n' if bootstrap.is_file() else ''
    if os.environ.get('SF_BOOTSTRAP_SAVED')=='1' and (BASE/'simsForge.env').is_file():
        init=(BASE/'simsForge.env').read_text()+'\n'+init
    if job.get('system_profile'):
        user='source '+shlex.quote(str(profile_path(job['system_profile'])))+'\n'
    else:
        user=job.get('environment_setup','')+'\n'
    modules=os.environ.get('SF_BOOTSTRAP_MODULES',os.environ.get('SF_BOOTSTRAP_MODULE','')).split()
    if not job.get('system_profile') and not job.get('environment_setup'):
        # Persist the site modules already inherited from the submission environment.
        modules=list(dict.fromkeys([m for m in os.environ.get('LOADEDMODULES','').split(':') if m]+modules))
    for module in modules:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.+/-]*',module):
            raise ValueError('Invalid bootstrapped module name')
        user+='\nmodule load '+shlex.quote(module)+'\n'
    return init+user

def publish_runtime(env, kind, extra=None):
    content=env.read_text()
    atomic_text(JOB_ENV,content)
    style,packages=requirements()
    doc=dict(schema='simsforge.runtime.v1',kind=kind,pair_style=style,
             required_packages=sorted(packages),mpi_ranks=ranks(job_config()),**(extra or {}))
    atomic_text(ROOT/'results/runtime.json',json.dumps(doc,indent=2)+'\n')
    print('Runtime verified for '+style,flush=True)

def installed_package_inventory(output):
    """Read the advertised package section only, not arbitrary help text."""
    section=re.search(r'(?im)^\s*Installed packages\s*:\s*$',output)
    if not section:
        return None
    lines=output[section.end():].lstrip().splitlines()
    tokens=[]
    for line in lines:
        if not line.strip() or line.lstrip().startswith(('List of','Individual','*')):
            break
        tokens.extend(line.split())
    return sorted(set(t for t in tokens if re.fullmatch(r'[A-Z][A-Z0-9-]*',t)))

def verify_managed_install(dest, packages=BUILD_PACKAGES, source_commit=None, recovered=False):
    """Verify an installed managed build. Missing optional packages do not block
    a job whose actual LAMMPS energy probe succeeds."""
    prefix=dest/'install'
    env=dest/'environment.sh'
    log=dest/'build.log'
    if not ((prefix/'bin/lmp').is_file() and (dest/'python/lammps/__init__.py').is_file() and env.is_file()):
        return False
    job=job_config()
    if uses_python():
        launcher=(job.get('mc_mpi_launcher') or 'mpirun -np {ranks}').replace('{ranks}','1')
        help_command=shlex.join(shlex.split(launcher)+[str(prefix/'bin/lmp'),'-h'])
    else:
        help_command=re.sub(r'\s+-partition\s+\d+x1(?=\s|$)','',job['launch_command'])
        if not help_command.endswith(' -in sims_file/main.in'):
            raise ValueError('Unrecognized native LAMMPS launcher.')
        help_command=help_command[:-len(' -in sims_file/main.in')]+' -h'
    inventory=None
    try:
        help_result=run(['bash','-c','set -e; source "$1"; '+help_command,'simsforge',str(env)],timeout=120,cwd=ROOT)
        with log.open('a') as f:
            f.write('\nManaged package inventory: '+help_command+'\nExit code: '+str(help_result.returncode)+'\n'+help_result.stdout+'\n')
        if help_result.returncode==0:
            inventory=installed_package_inventory(help_result.stdout)
    except (OSError,subprocess.TimeoutExpired) as error:
        with log.open('a') as f:
            f.write('\nManaged package inventory failed: '+str(error)+'\n')
    if inventory is None:
        print('Managed package inventory unavailable; checking actual job requirements. Details: '+str(log),flush=True)
    else:
        missing=sorted(set(packages)-set(inventory))
        if missing:
            print('Managed packages not advertised: '+', '.join(missing)+'; actual job probe determines compatibility.',flush=True)
    if not probe_env(env):
        print('Managed installation failed the actual job probe: '+str(dest),flush=True)
        return False
    if source_commit is None and (dest/'source/.git').exists():
        try:
            commit=run(['git','-C',str(dest/'source'),'rev-parse','HEAD']).stdout.strip()
            if re.fullmatch('[0-9a-f]{40}',commit): source_commit=commit
        except (OSError,subprocess.TimeoutExpired):
            pass
    info=dict(source_commit=source_commit,build_packages_requested=list(packages),
              build_packages=inventory or [],package_inventory_verified=inventory is not None,
              runtime_id=dest.name,build_log=str(log),recovered=recovered)
    atomic_text(dest/'verified.json',json.dumps(info,indent=2)+'\n')
    publish_runtime(env,'managed-recovered' if recovered else 'managed',info)
    atomic_text(BASE/'simsForge.env',env.read_text())
    return True

def build_runtime(policy, setup):
    # Only a separately scheduled preparation job may compile. No sudo, no pip/global changes.
    if not (os.environ.get('SLURM_JOB_ID') or os.environ.get('PBS_JOBID')):
        raise ValueError('Run managed builds in a site-approved preparation allocation.')
    if not policy.get('allow_build', True):
        raise ValueError('No compatible runtime; automatic user-local builds have been disabled by your local policy. To re-enable them, run python3 configure.py --allow-build.')
    for tool in ('cmake','mpicc','mpicxx'):
        if not shutil.which(tool): raise ValueError('Build needs '+tool+'; load site compiler/CMake/MPI modules in Job Builder.')
    # Native commands with an absolute executable bypass PATH and cannot use a managed build.
    job=job_config()
    if uses_python():
        launcher=shlex.split(job.get('mc_mpi_launcher') or 'mpirun -np {ranks}')[0]
        if not shutil.which(launcher):
            raise ValueError('Selected MPI build environment cannot locate '+launcher+'; refusing to begin compilation.')
    if not uses_python():
        if not any(t=='lmp' for t in shlex.split(job['launch_command'])):
            raise ValueError('Managed native builds require a PATH-resolved lmp command.')
    builds=BASE/'runtimes'
    builds.mkdir(parents=True,exist_ok=True,mode=0o700)
    import uuid
    dest=builds/('lammps-'+uuid.uuid4().hex[:12])
    dest.mkdir(mode=0o700)
    log=dest/'build.log'
    src=Path(policy['source']) if policy.get('source') else dest/'source'
    def step(cmd):
        print('Runtime build: '+shlex.join(cmd),flush=True)
        with log.open('a') as f:
            f.write(shlex.join(cmd)+'\n');f.flush()
            p=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
        if p.returncode: raise ValueError('Build failed; see '+str(log))
    if not policy.get('source'):
        step(['git','clone','--depth','1','--branch',BUILD_TAG,'https://github.com/lammps/lammps.git',str(src)])
    if not (src/'src/lammps.cpp').is_file(): raise ValueError('Full LAMMPS source unavailable: '+str(src))
    source_commit=run(['git','-C',str(src),'rev-parse','HEAD']).stdout.strip()
    if not re.fullmatch('[0-9a-f]{40}',source_commit):
        raise ValueError('Managed build requires a Git LAMMPS source checkout.')
    if run(['git','-C',str(src),'status','--porcelain','--untracked-files=no']).stdout.strip():
        raise ValueError('LAMMPS source has tracked modifications; use a clean trusted checkout.')
    prefix=dest/'install'
    build=dest/'build'
    packages=BUILD_PACKAGES
    # Pass a consistent MPI compiler toolchain and avoid automatically enabling Python-model extras.
    step(['cmake','-S',str(src/'cmake'),'-B',str(build),'-DCMAKE_BUILD_TYPE=Release',
          '-DBUILD_MPI=ON','-DBUILD_SHARED_LIBS=ON','-DMLIAP_ENABLE_PYTHON=OFF',
          '-DCMAKE_C_COMPILER='+shutil.which('mpicc'),'-DCMAKE_CXX_COMPILER='+shutil.which('mpicxx'),
          '-DCMAKE_INSTALL_PREFIX='+str(prefix),*['-DPKG_'+p+'=ON' for p in packages]])
    slots=min(8,max(1,int(os.environ.get('SLURM_CPUS_ON_NODE','1').split('(')[0]) if os.environ.get('SLURM_JOB_ID') else ranks(job)))
    step(['cmake','--build',str(build),'--parallel',str(slots)])
    step(['cmake','--install',str(build)])
    # Put the matching wrapper and library ahead of any site installation.
    if not (prefix/'bin/lmp').is_file() or not (src/'python/lammps/__init__.py').is_file():
        raise ValueError('Managed build missing executable or matching Python package: '+str(log))
    # Snapshot wrapper so future edits of the user's checkout do not change the runtime.
    shutil.copytree(src/'python/lammps',dest/'python/lammps')
    env=dest/'environment.sh'
    atomic_text(env,setup+'\nexport PATH='+shlex.quote(str(prefix/'bin'))+':"$PATH"\n'
                +'export LD_LIBRARY_PATH='+shlex.quote(str(prefix/'lib'))+':'+shlex.quote(str(prefix/'lib64'))+':"${LD_LIBRARY_PATH:-}"\n'
                +'export PYTHONPATH='+shlex.quote(str(dest/'python'))+':"${PYTHONPATH:-}"\n')
    if not verify_managed_install(dest,packages,source_commit):
        raise ValueError('Built runtime failed actual-job smoke test; see '+str(ROOT/'runtime-preflight.log')+' and '+str(log))


def shell_setup(setup, command, timeout=45):
    """Try a candidate in an isolated shell; do not alter the preparation process."""
    with tempfile.NamedTemporaryFile(mode='w',dir=BASE,delete=False) as f:
        f.write(setup)
        path=Path(f.name)
    try:
        try:
            return run(['bash','-c','set -e; source "$1"; '+command,'simsforge',str(path)],timeout=timeout,cwd=ROOT)
        except subprocess.TimeoutExpired:
            return subprocess.CompletedProcess([],124,'Site module command timed out: '+command)
    finally:
        path.unlink(missing_ok=True)

def module_variants(setup, family, limit=2):
    # Discover only names actually exposed by the cluster's module hierarchy.
    yield setup
    listing=shell_setup(setup,'printf "__SF_MODULE_LIST__\\n"; sf_module_names '+family)
    if listing.returncode: return
    names=[n for n in listing.stdout.split('__SF_MODULE_LIST__\n')[-1].splitlines() if re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.+/-]*',n)]
    for name in list(dict.fromkeys(names))[:limit]:
        candidate=setup+'\nmodule load '+shlex.quote(name)+'\n'
        if shell_setup(candidate,'true').returncode==0:
            yield candidate

def python_dependencies(setup):
    job=job_config()
    cmd='sf_python_ready'
    if uses_python():
        imports='import numpy'+('; import mpi4py' if ranks(job)>1 else '')
        cmd+=' && python3 -c '+shlex.quote(imports)
    return shell_setup(setup,cmd).returncode==0

def launcher_ready(setup):
    job=job_config()
    if uses_python():
        token=shlex.split(job.get('mc_mpi_launcher') or 'mpirun -np {ranks}')[0]
    else:
        token=shlex.split(job['launch_command'])[0]
    return shell_setup(setup,'command -v '+shlex.quote(token)+' >/dev/null').returncode==0

def build_tools(setup):
    names=['cmake','mpicc','mpicxx']
    if not read_policy().get('source'): names.append('git')
    return shell_setup(setup,' && '.join('command -v '+name+' >/dev/null' for name in names)).returncode==0

def discover_site_runtime(setup, candidate):
    """Try bounded module combinations with cheap dependency checks before MPI probes.
    Return one build-ready toolchain only if no installed runtime passes."""
    if not (ROOT/'bootstrap.sh').is_file(): return None
    build_setup=None
    seen=set()
    probe_count=0
    valid_python=False
    # Python, compiler and MPI must coexist in the same shell; hierarchy is queried after each load.
    for compiler in module_variants(setup,'compiler',1):
        for py in module_variants(compiler,'python',3):
            for mpi in module_variants(py,'mpi',2):
                if not python_dependencies(mpi): continue
                valid_python=True
                if not launcher_ready(mpi): continue
                if build_setup is None:
                    for cmake in module_variants(mpi,'cmake',1):
                        for git in module_variants(cmake,'git',1):
                            if build_tools(git) and launcher_ready(git) and python_dependencies(git):
                                build_setup=git
                                break
                        if build_setup is not None: break
                for lmp in module_variants(mpi,'lammps',3):
                    if lmp in seen or lmp==setup: continue
                    seen.add(lmp)
                    # Importing the wrapper is safe here; initializing LAMMPS occurs only in the MPI probe.
                    if uses_python():
                        if shell_setup(lmp,'python3 -c "import numpy, lammps"').returncode: continue
                    elif not launcher_ready(lmp): continue
                    if probe_count>=12: return build_setup
                    probe_count+=1
                    atomic_text(candidate,lmp)
                    print('simsForge: testing site module combination '+str(probe_count),flush=True)
                    if probe_env(candidate):
                        import hashlib
                        key=hashlib.sha256(lmp.encode()).hexdigest()[:16]
                        saved=BASE/'site-runtimes'/(key+'.sh')
                        atomic_text(saved,lmp)
                        publish_runtime(saved,'site-modules')
                        atomic_text(BASE/'simsForge.env',lmp)
                        return True
    if not valid_python:
        raise ValueError('No compatible Python environment with required NumPy/mpi4py was discovered. A LAMMPS rebuild alone cannot fix Python dependencies. See runtime-preflight.log; use a site Python module supplying these packages.')
    return build_setup


def prepare_runtime():
    import fcntl
    BASE.mkdir(parents=True,exist_ok=True,mode=0o700)
    # Shared filesystem lock prevents concurrent preparations building duplicate runtimes.
    with (BASE/'runtime.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        job=job_config()
        config=json.loads((ROOT/'config.json').read_text())
        for rel in ['configuration/structure.data','sims_file/potential.mod','sims_file/main.in']+['potentials/'+n for n in config['design']['potential']['manual']['files']]:
            if not (ROOT/rel).is_file(): raise ValueError('Missing package file: '+rel)
        setup=setup_text(job)
        with tempfile.TemporaryDirectory(dir=BASE) as d:
            candidate=Path(d)/'environment.sh'
            atomic_text(candidate,setup)
            # Prefer the explicit working environment; only use saved runtime after it fails.
            if probe_env(candidate):
                publish_runtime(candidate,'existing')
                if not (BASE/'simsForge.env').exists(): atomic_text(BASE/'simsForge.env',setup)
                return
            candidates=sorted((BASE/'runtimes').glob('*/environment.sh'))+sorted((BASE/'site-runtimes').glob('*.sh'))+[BASE/'simsForge.env']
            for env in candidates:
                if not env.is_file(): continue
                if env.parent.parent==BASE/'runtimes' and not (env.parent/'verified.json').is_file(): continue
                if probe_env(env):
                    info=env.parent/'verified.json'
                    publish_runtime(env,'saved',json.loads(info.read_text()) if info.is_file() else None)
                    return
            # A previous preparation may have finished cmake install but failed
            # before writing verified.json (e.g. optional package inventory).
            # Never trust the marker alone: re-probe the exact current job.
            for dest in sorted((BASE/'runtimes').glob('lammps-*')):
                if not dest.is_dir() or (dest/'verified.json').is_file():
                    continue
                if not (dest/'environment.sh').is_file():
                    continue
                print('simsForge: checking previously installed managed runtime '+dest.name,flush=True)
                if verify_managed_install(dest,recovered=True):
                    return
            selected=discover_site_runtime(setup,candidate)
            if selected is True: return
            if selected is None:
                if (ROOT/'bootstrap.sh').is_file():
                    raise ValueError('No compatible site runtime or complete build toolchain was found. Check runtime-preflight.log and available compiler, MPI, CMake and Git modules.')
                build_runtime(read_policy(),setup)
                return
            # Compile using the exact site toolchain chosen in the isolated search.
            atomic_text(candidate,selected)
            result=subprocess.run(['bash','-c','set -e; source "$1"; python3 "$2" --build-runtime "$1"','simsforge',str(candidate),str(ROOT/'configure.py')],cwd=ROOT)
            if result.returncode: raise ValueError('Managed runtime preparation failed; inspect the preparation output and build log.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Login-safe dependency check in current environment')
    parser.add_argument('--compute', action='store_true', help='Run isolated MPI/LAMMPS smoke test inside allocation')
    parser.add_argument('--profile', default='default')
    parser.add_argument('--import-env')
    parser.add_argument('--module', action='append')
    parser.add_argument('--wrapper-tag', help='Explicitly download matching official LAMMPS Python wrapper (login node only)')
    parser.add_argument('--replace', action='store_true')
    parser.add_argument('--prepare-runtime', action='store_true')
    parser.add_argument('--probe-runtime', action='store_true')
    parser.add_argument('--build-runtime', help=argparse.SUPPRESS)
    parser.add_argument('--allow-build', action='store_true', help='Persist permission for user-local LAMMPS builds')
    parser.add_argument('--revoke-build', action='store_true')
    parser.add_argument('--source', help='Trusted full LAMMPS Git checkout for managed builds')
    args = parser.parse_args()
    try:
        if args.allow_build or args.revoke_build or args.source:
            approve_build(args)
            return 0
        if args.build_runtime:
            build_runtime(read_policy(),Path(args.build_runtime).read_text())
            return 0
        if args.prepare_runtime:
            prepare_runtime()
            return 0
        if args.probe_runtime: return 0 if actual_probe() else 1
        if args.check or args.compute: return 0 if check(args.compute)['ok'] else 1
        return configure(args)
    except (OSError, ValueError, subprocess.TimeoutExpired) as e:
        print('simsForge configuration: '+str(e), file=sys.stderr)
        return 1

if __name__ == '__main__':
    sys.exit(main())
