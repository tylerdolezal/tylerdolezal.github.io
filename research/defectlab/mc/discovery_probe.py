"""Two-sided dilute transmutation probe for binary fixed-geometry bulk discovery."""
import argparse
import math
import os
from pathlib import Path

import numpy as np

from .calibration import KB_EV_K
from .calibration_runner import launch, read_json, atomic_json, require, digest


def verify_inputs(root, model):
    """Fail if original packaged inputs or potential bytes were replaced."""
    manual = read_json(root/'config.json')['design']['potential']['manual']
    expected = {'configuration/structure.data', 'sims_file/initialize.in',
                'sims_file/potential.mod', *('potentials/'+n for n in manual['files'])}
    hashes = model.get('fingerprints', {})
    require(set(hashes) == expected, 'Discovery requires complete fingerprints of the packaged inputs.')
    for name in sorted(expected):
        path = root/name
        require(path.is_file() and digest(path) == hashes[name], f'Discovery input fingerprint mismatch: {name}')


def probe_costs(state, ref, solute):
    """Measure both directions at identical coordinates, without relaxing trials."""
    ids, labels, coords = state.arrays()
    require(len(ids)>0 and np.isin(labels, [ref, solute]).all()
            and 1<=ref<=state.ntypes and 1<=solute<=state.ntypes and ref!=solute,
            'Discovery requires exactly two active substitutional species and no spectators.')
    sites = ids[np.unique(np.linspace(0, len(ids)-1, min(4,len(ids)), dtype=int))]
    result = {}
    for host, guest in [(ref,solute),(solute,ref)]:
        n=int(state.lmp.extract_global('nlocal'))
        state.lmp.numpy.extract_atom('type')[:n] = host
        base=state.score()
        samples=[]
        for atom in sites:
            state.transmute(int(atom),host,guest)
            samples.append(float(state.score()-base))
            state.transmute(int(atom),guest,host)
        result[f'{host}_to_{guest}']=samples
        state.check_positions(state.arrays()[2], coords)
    return result


def range_from_costs(costs, ref, solute, temperature, index, points):
    require(type(temperature) in (int,float) and math.isfinite(temperature) and temperature>0,
            'Invalid discovery temperature.')
    require(type(index) is int and type(points) is int and 2<=points<=100 and 0<=index<points,
            'Invalid discovery point index.')
    forward=costs[f'{ref}_to_{solute}']; reverse=costs[f'{solute}_to_{ref}']
    require(len(forward)>0 and len(reverse)>0 and all(math.isfinite(v) for v in forward+reverse),
            'Invalid dilute energy costs.')
    # Both limits expressed in the same gauge: mu_solute - mu_ref.
    dilute_ref=float(np.mean(forward))
    dilute_solute=-float(np.mean(reverse))
    # Ideal-mixing span for 1..99 at.% plus minimum padding. Not an equilibrium prediction.
    padding=max(.05,KB_EV_K*temperature*math.log(99.))
    # Round outward to micro-eV to suppress insignificant floating-point MPI noise.
    lower=math.floor((min(dilute_ref,dilute_solute)-padding)*1e6)/1e6
    upper=math.ceil((max(dilute_ref,dilute_solute)+padding)*1e6)/1e6
    value=upper if index==points-1 else lower+(upper-lower)*index/(points-1)
    require(math.isfinite(value) and lower<upper,'Invalid discovery range.')
    return {'schema':'simsforge.sgc-discovery-probe.v1','method':'dilute_energy_probe',
            'temperature_K':temperature,'reference_type':ref,'active_types':[ref,solute],
            'index':index,'points':points,'forward_cost_eV':dilute_ref,
            'reverse_cost_eV':-dilute_solute,'site_costs_eV':costs,
            'padding_eV':padding,'lower_eV':lower,'upper_eV':upper,
            'delta_mu_eV':{str(ref):0.,str(solute):value},
            'geometry':'fixed original bulk coordinates and volume; no relaxation; production uses original chemistry'}


def main(request_path, output):
    root=Path.cwd()
    cfg=read_json(root/'config.json')
    request=read_json(request_path)
    d=request['discovery']
    metadata=read_json(root/'configuration'/'metadata.json')
    require(metadata.get('geometry') in ('bulk',None) and
            (metadata.get('geometry')=='bulk' or d.get('confirm_manual_bulk') is True) and
            not metadata.get('defect') and not metadata.get('defect_inserted') and
            not metadata.get('frozen_atom_ids') and not (metadata.get('mechanical') or {}).get('enabled'),
            'Discovery requires confirmed defect-free bulk.')
    require(cfg['design']['structure']['boundary']==['p']*3,'Discovery requires 3D periodicity.')
    types=d['active_types']; ref=d['reference_type']
    require(isinstance(types,list) and len(types)==2 and all(type(t) is int and t>0 for t in types)
            and len(set(types))==2 and ref in types,'Binary discovery requires two distinct types.')
    solute=next(t for t in types if t!=ref)
    verify_inputs(root,cfg['energy_model'])
    job=cfg['job']; ranks=int(job.get('nodes',1))*int(job.get('mpi_processes_per_node',1))
    comm=None
    if ranks>1:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
        require(comm.Get_size()==ranks,'Discovery MPI rank count does not match allocation.')
    rank=comm.Get_rank() if comm is not None else 0
    os.environ['OMP_NUM_THREADS']=str(job.get('threads_per_process',1))
    with launch(comm) as (_, state):
        require(state.size==ranks,'Discovery LAMMPS rank count differs from job.')
        costs=probe_costs(state,ref,solute)
    report=range_from_costs(costs,ref,solute,request['temperature_K'],d['index'],d['points'])
    report['fingerprints']=cfg['energy_model']['fingerprints']
    if rank==0:
        atomic_json(output,report)
    if comm is not None: comm.Barrier()


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    args=parser.parse_args()
    main(args.request,args.out)
    return 0


if __name__=='__main__':
    raise SystemExit(cli())
