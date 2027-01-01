"""Validation-only shared CPU workflow orchestration.

ASE supplies the integrators/NEB optimizer for both calculator adapters. The
native route still evaluates energy, forces and virial in LAMMPS ML-MACE.
No backend fallback, thermostat substitution, or production UI enabling.
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from ase import units
from ase.calculators.calculator import Calculator, all_changes
from ase.md.verlet import VelocityVerlet
from ase.md.nose_hoover_chain import NoseHooverChainNVT, IsotropicMTKNPT
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.optimize import FIRE, BFGS
from ase.mep import NEB
from ase.io import write
from ase.calculators.singlepoint import SinglePointCalculator

def require(ok, msg):
    if not ok: raise ValueError(msg)

def pos(v, name):
    require(type(v) in (int,float) and math.isfinite(v) and v>0, f'Invalid {name}')
    return float(v)

def integer(v, name, lo=1, hi=100000):
    require(type(v) is int and lo<=v<=hi,f'Invalid {name}')
    return v

def validate_method(spec):
    method=spec['method']
    require(method.get('validation_only') is True,'Experimental workflows require explicit validation_only flag')
    stages=method.get('stages')
    require(isinstance(stages,list) and 1<=len(stages)<=12,'Expected 1–12 workflow stages')
    full=spec['boundary']==['p']*3
    fixed=bool(spec.get('frozen_atom_ids'))
    require(spec['backend']['device']=='cpu','CPU-only workflow candidate')
    for s in stages:
        k=s.get('kind')
        require(k in ('minimize','nve','nvt','npt','strain','mc','neb'),'Unknown workflow stage')
        if k=='minimize':
            require(s.get('algorithm') in ('FIRE','BFGS'),'Choose common FIRE or BFGS')
            pos(s.get('fmax_eV_A'),'force tolerance');integer(s.get('steps'),'steps')
        elif k=='mc':
            require(full and not fixed and s.get('stage',{}).get('kind') in ('canonical_swap','sgc_transmute'),
                    'Coupled validation supports only static fixed-count canonical or SGC moves in periodic cells')
            m=s['stage']
            require(m.get('gc_sampling','static')=='static' and not any(m.get(q) for q in ('bulk_reference','gc_minimization','site_canonical','composition_initialization','csro','checkpoint_end')), 'Unsupported coupled MC options')
            integer(m.get('attempts'),'attempts',hi=2000000)
        elif k=='neb':
            require(len(stages)==1 and full and not fixed and s.get('endpoint')=='configuration/endpoint.data','NEB requires one fully periodic, unconstrained stage and explicit endpoint')
            integer(s.get('images'),'images',3,15);integer(s.get('steps'),'steps');pos(s.get('fmax_eV_A'),'fmax')
            require(type(s.get('climb')) is bool,'Specify climbing-image flag')
        else:
            integer(s.get('steps'),'MD steps');integer(s.get('sample_every'),'sample interval')
            pos(s.get('dt_fs'),'timestep');pos(s.get('temperature_K'),'temperature')
            integer(s.get('seed'),'seed',0,2**32-1)
            require(s['sample_every']<=s['steps'],'Sample interval exceeds MD steps')
            if k in ('nvt','npt','strain'):
                pos(s.get('tdamp_fs'),'temperature damping')
            if k in ('npt','strain'):
                require(full and not fixed,'Variable cell requires fully periodic unconstrained cell')
            if k=='npt':
                require(type(s.get('pressure_bar')) in (int,float) and math.isfinite(s['pressure_bar']),'Invalid pressure')
                pos(s.get('pdamp_fs'),'pressure damping')
            if k=='strain':
                require(s.get('axis') in (0,1,2) and type(s.get('strain_increment')) in (float,int) and 0<s['strain_increment']<=.02,'Invalid uniaxial strain increment')
                integer(s.get('increments'),'increments',1,50)

class LammpsForceCalculator(Calculator):
    """ASE calculator interface to the *native* LAMMPS CPU model.

    Only physical potential forces/stress are taken from LAMMPS; momenta
    remain in the common integrator. Same model, no engine substitution.
    """
    implemented_properties=['energy','free_energy','forces','stress']
    def __init__(self, adapter):
        super().__init__()
        self.adapter=adapter

    def check_state(self, atoms, tol=1e-15):
        changes=super().check_state(atoms,tol=tol)
        if self.atoms is not None and any(not np.array_equal(atoms.arrays[k],self.atoms.arrays[k]) for k in ('id','type')):
            changes.append('numbers')
        return changes

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms,properties,system_changes)
        self.adapter.set_geometry(atoms)
        e,f,s=self.adapter.evaluate()
        require(s is not None,'Native MACE stress unavailable')
        self.results={'energy':e,'free_energy':e,'forces':f.copy(),
                      'stress':s.copy()}

def active_atoms(adapter,spec):
    if spec['backend']['engine']=='lammps':
        atoms=adapter.atoms.copy()
        atoms.calc=LammpsForceCalculator(adapter)
        return atoms
    return adapter.atoms

def max_force(atoms):
    return float(np.max(np.linalg.norm(atoms.get_forces(),axis=1)))

def frame(atoms, step):
    stress=atoms.get_stress(voigt=False,apply_constraint=False)
    total=atoms.get_stress(voigt=False,apply_constraint=False,include_ideal_gas=True)
    values=[step,float(atoms.get_potential_energy()),float(atoms.get_kinetic_energy()),
            float(atoms.get_temperature()),float(atoms.get_volume()),*atoms.cell.lengths(),
            *stress.ravel(),*total.ravel()]
    require(np.isfinite(values).all(),'Nonfinite MD state')
    return values

FIELDS=['step','potential_eV','kinetic_eV','temperature_K','volume_A3','lx_A','ly_A','lz_A']+[f'potential_s{i}{j}_eV_A3' for i in 'xyz' for j in 'xyz']+[f'total_s{i}{j}_eV_A3' for i in 'xyz' for j in 'xyz']

def thermalize(atoms,s):
    MaxwellBoltzmannDistribution(atoms,temperature_K=s['temperature_K'],rng=np.random.default_rng(s['seed']))
    Stationary(atoms,preserve_temperature=True)
    # Stationary applies constraints when setting momenta.
    require(np.isfinite(atoms.get_momenta()).all(),'Invalid initial momenta')

def integrate(atoms,s,where,init=False,steps=None):
    steps=s['steps'] if steps is None else steps
    if init or not atoms.has('momenta'):thermalize(atoms,s)
    fixed=np.concatenate([c.get_indices() for c in atoms.constraints]) if atoms.constraints else np.array([],dtype=int)
    before=atoms.positions[fixed].copy()
    dt=s['dt_fs']*units.fs
    kind=s['kind']
    if kind=='nve':dyn=VelocityVerlet(atoms,dt)
    elif kind=='npt':
        dyn=IsotropicMTKNPT(atoms,dt,temperature_K=s['temperature_K'],
             pressure_au=s['pressure_bar']*units.bar,tdamp=s['tdamp_fs']*units.fs,pdamp=s['pdamp_fs']*units.fs)
    elif len(fixed):
        # NHC implementation assumes unconstrained degrees of freedom.
        dyn=Langevin(atoms,dt,temperature_K=s['temperature_K'],friction=1/(s['tdamp_fs']*units.fs),fixcm=False,rng=np.random.default_rng(s['seed']))
    else:dyn=NoseHooverChainNVT(atoms,dt,temperature_K=s['temperature_K'],tdamp=s['tdamp_fs']*units.fs)
    rows=[frame(atoms,0)]
    sample=s['sample_every']
    for i in range(1,steps+1):
        dyn.run(1)
        if i%sample==0 or i==steps: rows.append(frame(atoms,i))
    require(np.allclose(atoms.positions[fixed],before,rtol=0,atol=1e-8),'Frozen atom moved during MD')
    with (where/'thermo.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(FIELDS);w.writerows(rows)
    return {'kind':kind,'integrator':type(dyn).__name__,'steps':steps,'initial':dict(zip(FIELDS,rows[0])),
            'final':dict(zip(FIELDS,rows[-1])),'samples':len(rows),
            'max_nve_energy_drift_eV':max(abs(r[1]+r[2]-rows[0][1]-rows[0][2]) for r in rows) if kind=='nve' else None}

def minimize(atoms,s,where,check):
    start=float(atoms.get_potential_energy())
    opt={'FIRE':FIRE,'BFGS':BFGS}[s['algorithm']]
    with opt(atoms,logfile=str(where/'optimizer.log')) as dyn:
        converged=bool(dyn.run(fmax=s['fmax_eV_A'],steps=1 if check else s['steps']))
        n=int(dyn.nsteps)
    return {'kind':'minimize','algorithm':s['algorithm'],'steps':n,'initial_energy_eV':start,
            'final_energy_eV':float(atoms.get_potential_energy()),'fmax_eV_A':max_force(atoms),'converged':converged}

def neb_stage(atoms,root,s,spec,where,check,helpers):
    read_structure=helpers['load_structure']
    end=read_structure(root/s['endpoint'],spec['type_mapping'],spec['boundary'],spec.get('frozen_atom_ids',[]))
    require(np.array_equal(end.arrays['id'],atoms.arrays['id']) and np.array_equal(end.arrays['type'],atoms.arrays['type'])
            and np.allclose(end.cell,atoms.cell,atol=1e-12,rtol=0),'NEB endpoint IDs, types or cells differ')
    calc=atoms.calc
    end.calc=calc
    # Both endpoints independently optimized with the same calculator. IDs and
    # cell kept identical. For validation use the same optimizer in both paths.
    tol=s.get('endpoint_fmax_eV_A',s['fmax_eV_A'])
    for index,a in enumerate((atoms,end)):
        with FIRE(a,logfile=str(where/f'endpoint-{index}.log')) as opt:
            ok=opt.run(fmax=tol,steps=1 if check else s.get('endpoint_steps',300))
        require(check or ok,'NEB endpoint did not converge')
    images=[atoms]+[atoms.copy() for _ in range(s['images']-2)]+[end]
    for a in images:a.calc=calc
    neb=NEB(images,climb=s['climb'],parallel=False,allow_shared_calculator=True,method='improvedtangent')
    neb.interpolate(mic=True)
    with FIRE(neb,logfile=str(where/'neb.log')) as opt:
        converged=bool(opt.run(fmax=s['fmax_eV_A'],steps=1 if check else s['steps']))
        n=int(opt.nsteps)
    energies=[]; snapshots=[]
    for a in images:
        e=float(a.get_potential_energy());f=a.get_forces(apply_constraint=False).copy()
        energies.append(e)
        c=a.copy();c.calc=SinglePointCalculator(c,energy=e,forces=f);snapshots.append(c)
    write(where/'path.extxyz',snapshots)
    with (where/'path.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['image','energy_eV','relative_eV']);w.writerows((i,e,e-energies[0]) for i,e in enumerate(energies))
    return {'kind':'neb','climb':s['climb'],'images':len(images),'steps':n,'converged':converged,
            'barrier_eV':max(energies)-energies[0],'reaction_eV':energies[-1]-energies[0],'energies_eV':energies}

def run_workflow(root,spec,adapter,provenance,check,helpers):
    import tempfile
    from mc.ase_state import ASEState
    from mc.engine import run_state_stage
    validate_method(spec)
    atoms=active_atoms(adapter,spec)
    source=root/'configuration/structure.data'
    masses=helpers['source_masses'](source,spec['type_mapping'])
    atom_masses=np.array([masses[int(t)] for t in atoms.arrays['type']])
    atoms.set_masses(atom_masses)
    initial_e=float(atoms.get_potential_energy())
    def execute(out):
        summaries=[];reset=True;complete=True
        for i,s in enumerate(spec['method']['stages'],1):
            where=out/f'stage-{i:03}-{s["kind"]}';where.mkdir()
            k=s['kind'];before=float(atoms.get_potential_energy())
            if k=='minimize':
                summary=minimize(atoms,s,where,check);complete &= summary['converged'] or check;reset=True
            elif k=='mc':
                # Same MC kernel and state contract; native force calculator
                # writes changed species to LAMMPS before each energy score.
                stage={**s['stage'],'id':f'{i:03}','snapshot_every':0,'trace_format':'scientific','validation_mode':True}
                if check:stage['attempts']=min(stage['attempts'],4)
                state=ASEState(atoms,spec['type_mapping'],[masses[j] for j in range(1,len(masses)+1)])
                summary=run_state_stage(state,stage,where)
                summary.update(kind='mc',mc_kind=stage['kind'])
                # Fresh velocities after MC; avoid unphysical retention of
                # kinetic energy when species/masses change.
                reset=True
            elif k=='neb':
                summary=neb_stage(atoms,root,s,spec,where,check,helpers);complete &= summary['converged'] or check
            elif k=='strain':
                base=atoms.cell.lengths().copy();curve=[];count=1 if check else s['increments']
                for j in range(1,count+1):
                    lengths=base.copy();lengths[s['axis']]*=1+j*s['strain_increment']
                    atoms.set_cell(lengths,scale_atoms=True)
                    sub=where/f'increment-{j:03}';sub.mkdir()
                    q=integrate(atoms,{**s,'kind':'nvt'},sub,init=reset,steps=1 if check else s['steps']);reset=False
                    curve.append({'engineering_strain':j*s['strain_increment'],'axis_stress_eV_A3':q['final'][f'total_s{"xyz"[s["axis"]]}{"xyz"[s["axis"]]}_eV_A3'],'volume_A3':q['final']['volume_A3']})
                helpers['write_json'](where/'stress-strain.json',curve)
                summary={'kind':k,'curve':curve}
            else:
                summary=integrate(atoms,s,where,init=reset,steps=1 if check else s['steps']);reset=False
            summary.update(stage=i,stage_initial_energy_eV=before,stage_final_energy_eV=float(atoms.get_potential_energy()))
            helpers['write_json'](where/'workflow-stage.json',summary);summaries.append(summary)
            helpers['write_final_data'](where/'final.data',atoms,spec,source)
            # A nonconverged optimization cannot certify an ensuing workflow.
            if not complete:break
        result={'schema':'simsforge.workflow-validation.v1','backend':provenance,
                'status':'complete' if complete else 'not_converged','atom_count':len(atoms),
                'initial_energy_eV':initial_e,'final_energy_eV':float(atoms.get_potential_energy()),
                'stages':summaries,'type_mapping':spec['type_mapping'],'boundary':spec['boundary'],
                'orchestrator':'ASE common integrators/optimizers; selected backend calculator',
                'final_box_lengths_A':atoms.cell.lengths().tolist()}
        helpers['write_json'](out/'summary.json',result)
        helpers['write_final_data'](out/'final.data',atoms,spec,source)
        if not check:print(json.dumps({'status':result['status'],'stage_count':len(summaries),'final_energy_eV':result['final_energy_eV']},allow_nan=False))
        return 0 if complete else 2
    if check:
        with tempfile.TemporaryDirectory(prefix='.simsforge-workflow-',dir=root) as t:
            return execute(Path(t))
    out=root/'results';out.mkdir(exist_ok=False)
    return execute(out)
