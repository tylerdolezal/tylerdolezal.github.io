"""Run explicitly with mpirun -np 1/2/4/8 python -m mc.test_gc_mpi_driver [--native].
The mock backend uses real MPI collectives and independently redistributed owned atoms.
Native mode is a separate test of LAMMPS library APIs (not a physical potential validation).
"""
import sys
import json
import os
import tempfile
from pathlib import Path
import numpy as np
from .engine import LammpsState, SharedRandom, FixedSites, Canonical, run_stage, trial_score
from .gc_reference import minimize,settings

comm=rank=size=None

class Backend:
    def __init__(self):
        self.numpy=self;self.group=None;self.nonconverged=False;self.offset=0;self.minimizations=0
        self.set_rows([(1,1,[1.,1.,1.],[.1,0,0],0),(2,2,[6.,6.,6.],[.2,0,0],0)],0)
    def set_rows(self,rows,offset):
        self.rows=[r for i,r in enumerate(rows) if (i+offset)%size==rank]
        self.data={'id':np.array([r[0] for r in self.rows],dtype=int),'type':np.array([r[1] for r in self.rows],dtype=int),'x':np.array([r[2] for r in self.rows]).reshape(-1,3),'v':np.array([r[3] for r in self.rows]).reshape(-1,3),'image':np.array([r[4] for r in self.rows],dtype=int),'f':np.zeros((len(self.rows),3))}
    def allrows(self):
        return sorted([r for chunk in comm.allgather(list(zip(*[self.data[k].tolist() for k in ('id','type','x','v','image')]))) for r in chunk])
    def extract_atom(self,k):return self.data[k]
    def extract_setting(self,k):return {'world_size':size,'dimension':3,'molecule_flag':0,'ntypes':3}[k]
    def extract_global(self,k):return {'units':'metal','nlocal':len(self.data['id'])}[k]
    def extract_box(self):return [0]*3,[12]*3,0,0,0,[1]*3,0
    def get_natoms(self):return comm.allreduce(len(self.data['id']))
    def extract_compute(self,*args):return comm.allreduce(float(np.sum(self.data['x']**2)))
    def has_id(self,*args):return False
    def available_ids(self,category):return ['all']+[None]*31 if category=='group' else []
    def version(self):return 20250722
    def command(self,s):
        if s.startswith('group ') and ' id ' in s:self.group=int(s.split()[-1])
        if s.startswith('delete_atoms'):self.set_rows([r for r in self.allrows() if 'group all' not in s and r[0]!=self.group],1)
        if s.startswith('minimize'):
            self.minimizations+=1
            self.offset=(self.offset+1)%size
            rows=self.allrows();self.set_rows([(i,t,(np.array(x)+.05).tolist(),[0.,0.,0.],im+1) for i,t,x,v,im in rows],self.offset)
            if self.nonconverged:self.data['f'][:]=1
    def create_atoms(self,n,ids,types,xyz,**opts):
        xyz=np.array(xyz).reshape(-1,3);v=np.array(opts.get('v',[0.]*(3*n))).reshape(-1,3);im=opts.get('image',[0]*n)
        self.set_rows(self.allrows()+list(zip(ids,types,xyz.tolist(),v.tolist(),im)),2);return n

def catalog():
    # All ranks share a job-relative immutable site catalog.
    tmp=tempfile.TemporaryDirectory(dir=Path.cwd()) if rank==0 else None
    name=comm.bcast(Path(tmp.name).name if rank==0 else None,root=0)
    root=Path(name)
    manifest={'schema':'simsforge.interstitial-sites.v1','pbc':[True]*3,
              'bounds':{'lo':[0]*3,'hi':[12]*3},'host_atom_count':2,'host_id_max':2,
              'host_reference':[[1,1.,1.,1.],[2,6.,6.,6.]],
              'sites':[{'id':'O1','position_A':[5.,5.,5.]}]}
    if rank==0:(root/'sites.json').write_text(json.dumps(manifest))
    comm.Barrier()
    return tmp,root

def spec(root):
    return dict(id='001',kind='fixed_site_gcmc',attempts=20,temperature_K=600,seed=524,
                interstitial_type=3,mu_eV=0.,site_manifest=str(root/'sites.json'),
                gc_sampling='relaxation-assisted',gc_minimization=settings({'ftol_eV_A':1e-4}),
                validation_mode=True)

class SiteRng:
    def randrange(self,n):return 0
    def choice(self,seq):return seq[0]

def check_snapshot(state,before):
    after=state.snapshot()
    for k in before:
        if k in ('id','type','image'):np.testing.assert_array_equal(after[k],before[k])
        else:np.testing.assert_allclose(after[k],before[k],rtol=0,atol=1e-8)

def exercise_trials(lmp,native):
    tmp,root=catalog()
    try:
        state=LammpsState(lmp,comm);state.validation=True
        cfg=spec(root);handler=FixedSites(state,cfg)
        state.relaxation=cfg['gc_minimization'];e=minimize(state,state.relaxation)['energy_eV']
        # Force deterministic rejected/accepted insertion and deletion, so no
        # acceptance branch depends on the chosen potential or MPI reduction.
        for i,(decision,filled) in enumerate([('rejected',False),('accepted',False),('rejected',True),('accepted',True)],1):
            assert bool(handler.occupied)==filled
            before=state.snapshot()
            e,row=handler.trial(i,e,0. if decision=='rejected' else -float('inf'),SiteRng(),600.)
            assert row[4]==decision and row[3]==('delete' if filled else 'insert')
            if decision=='rejected':check_snapshot(state,before)
            assert len(set(comm.allgather(e)))==1
        assert state.rollback_count==2 and state.rollback_energy_audits==2
        assert state.relaxation_calls==4 and handler.occupied==set()
        canonical=Canonical(state,{'swap_types':[1,2]},fixed_sites=handler)
        for i,decision in enumerate(('rejected','accepted'),1):
            before=state.snapshot()
            e,row=canonical.trial(i,e,0. if decision=='rejected' else -float('inf'),SiteRng(),600.)
            assert row[5]==decision
            if decision=='rejected':check_snapshot(state,before)
            else:assert not np.array_equal(state.snapshot()['type'],before['type'])
        if not native:
            # A failed global force-convergence check must roll back and halt.
            before=state.snapshot();lmp.nonconverged=True
            state.insert(3,3,np.array([5.,5.,5.]))
            try:trial_score(state,before,e)
            except RuntimeError as error:assert 'convergence not verified' in str(error)
            else:raise AssertionError('Expected nonconvergence')
            check_snapshot(state,before)
            # Real production driver with canonical + GC kernels, trace and final audit.
            fresh=Backend()
            cfg.update(kind='hybrid_c_gcmc',swap_types=[1,2],gc_move_fraction=.5,attempts=40,
                       trace_format='scientific',observables_every=10,mu_eV=100.)
            summary=run_stage(fresh,cfg,root/'production',comm=comm)
            assert summary['mpi_ranks']==size and summary['attempts']==40
            assert summary['relaxation_calls']==40 and summary['rollback_count']>0
            assert summary['canonical_attempts']>0 and summary['gcmc_attempts']>0
            assert summary['rollback_energy_audits']==summary['rollback_count']+1
            signature={k:summary[k] for k in ('canonical_attempts','gcmc_attempts','accepted_swaps','accepted_insertions','accepted_deletions','rollback_count','final_interstitials')}
            assert len(set(comm.allgather(json.dumps(signature,sort_keys=True))))==1
            if rank==0:print('RA hybrid stage signature:',json.dumps(signature,sort_keys=True),flush=True)
            # Test static production on an independent state, preserving frozen-coordinate semantics.
            cfg.update(gc_sampling='static',attempts=40)
            static=run_stage(Backend(),cfg,root/'static',comm=comm)
            assert static['mpi_ranks']==size and static['max_position_drift_A']==0. and 'relaxation_calls' not in static
    finally:
        comm.Barrier()
        if tmp is not None:tmp.cleanup()

def main():
    global comm,rank,size
    from mpi4py import MPI
    comm=MPI.COMM_WORLD;rank,size=comm.rank,comm.size
    native='--native' in sys.argv
    if native:
        from lammps import lammps
        lmp=lammps(comm=comm,cmdargs=['-screen','none','-log','none'])
        for cmd in ['units metal','atom_style atomic','boundary p p p','atom_modify map array','region box block 0 12 0 12 0 12','create_box 3 box','create_atoms 1 single 1 1 1','create_atoms 2 single 6 6 6','mass * 1','pair_style lj/cut 2.5','pair_coeff * * 0.1 1.0','thermo_style custom step pe press fnorm','run 0']:lmp.command(cmd)
    else:lmp=Backend()
    s=LammpsState(lmp,comm);energy=s.score();saved=s.snapshot()
    rng=SharedRandom(123,s);draw=rng.random();assert len(set(comm.allgather(draw)))==1
    for filled in (False,True):
        if filled:s.insert(3,2,np.array([5.,5.,5.]))
        e=s.score();before=s.snapshot()
        if filled:s.delete(3)
        else:s.insert(3,2,np.array([5.,5.,5.]))
        minimize(s,settings({'ftol_eV_A':1e-4}))
        s.restore_snapshot(before,e)
        for k in before:np.testing.assert_allclose(s.snapshot()[k],before[k],rtol=0,atol=1e-8)
        if filled:s.delete(3);s.score()
    for k in saved:np.testing.assert_allclose(s.snapshot()[k],saved[k],rtol=0,atol=1e-8)
    if native:
        lmp.command('displace_atoms all move 6.5 0.0 0.0 units box')
        s.score()
        s.restore_snapshot(saved,energy)
        check_snapshot(s,saved)
    exercise_trials(lmp,native)
    if native:lmp.close()
    if rank==0:print(f'GC {("native" if native else "mock")} collective rollback passed at {size} ranks')

if __name__=='__main__':main()
