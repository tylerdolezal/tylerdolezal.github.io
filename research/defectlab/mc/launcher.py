"""Serial package orchestration; MPI is launched only for the computational driver."""
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

def mpi_command(job, ranks, args):
    cmd=[sys.executable,*args]
    if job.get('environment')=='hpc' or ranks>1:
        launcher=job.get('mc_mpi_launcher') or 'mpirun -np {ranks}'
        if '{ranks}' not in launcher: raise RuntimeError('MPI launcher must contain {ranks}')
        cmd=shlex.split(launcher.replace('{ranks}',str(ranks)))+cmd
    return cmd

def driver_command(root):
    job=json.loads((Path(root)/'config.json').read_text())['job']
    ranks=int(job.get('nodes',1))*int(job.get('mpi_processes_per_node',1))
    return mpi_command(job,ranks,['-c','from mc.execute_plan import cli; raise SystemExit(cli())'])

def reference_command(root):
    job=json.loads((Path(root)/'config.json').read_text())['job']
    # The LAMMPS library calls MPI_Init even with a single rank. HPC must use
    # the same configured launcher that passed the multi-rank runtime probe.
    return mpi_command(job,1,['-m','mc.gc_reference'])

def reference_cli():
    root=Path(__file__).resolve().parents[1]
    return subprocess.call(reference_command(root),cwd=root)

def cli():
    root=Path(__file__).resolve().parents[1]
    if any(k in os.environ for k in ("OMPI_COMM_WORLD_RANK","PMI_RANK","PMIX_RANK")) and "OMPI_COMM_WORLD_SIZE" in os.environ:
        raise RuntimeError("Launch execute.py directly; it launches MPI internally.")
    from .gc_reference import ensure_prepared
    ensure_prepared(root,allow_create=not (os.environ.get("SLURM_JOB_ID") or os.environ.get("PBS_JOBID")))
    return subprocess.call(driver_command(root),cwd=root)
