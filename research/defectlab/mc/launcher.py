"""Serial package orchestration; MPI is launched only for the computational driver."""
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

def driver_command(root):
    job=json.loads((Path(root)/'config.json').read_text())['job']
    ranks=int(job.get('nodes',1))*int(job.get('mpi_processes_per_node',1))
    cmd=[sys.executable,'-c','from mc.execute_plan import cli; raise SystemExit(cli())']
    if job.get('environment')=='hpc' or ranks>1:
        launcher=job.get('mc_mpi_launcher') or 'mpirun -np {ranks}'
        if '{ranks}' not in launcher: raise RuntimeError('MPI launcher must contain {ranks}')
        cmd=shlex.split(launcher.replace('{ranks}',str(ranks)))+cmd
    return cmd

def cli():
    root=Path(__file__).resolve().parents[1]
    if any(k in os.environ for k in ("OMPI_COMM_WORLD_RANK","PMI_RANK","PMIX_RANK")) and "OMPI_COMM_WORLD_SIZE" in os.environ:
        raise RuntimeError("Launch execute.py directly; it launches MPI internally.")
    from .gc_reference import ensure_prepared
    ensure_prepared(root,allow_create=not (os.environ.get("SLURM_JOB_ID") or os.environ.get("PBS_JOBID")))
    return subprocess.call(driver_command(root),cwd=root)
