"""Run explicitly with mpirun -np 1/2/4/8 python -m mc.test_gc_mpi_driver [--native].
The mock backend uses real MPI collectives and independently redistributed owned atoms.
Native mode is a separate test of LAMMPS library APIs (not a physical potential validation).
"""
import sys
import numpy as np
from .engine import LammpsState, SharedRandom
from .gc_reference import minimize,settings

comm=rank=size=None

class Backend:
    def __init__(self):
        self.numpy=self;self.group=None
        self.set_rows([(1,1,[1.,1.,1.],[.1,0,0],0),(2,1,[6.,6.,6.],[.2,0,0],0)],0)
    def set_rows(self,rows,offset):
        self.rows=[r for i,r in enumerate(rows) if (i+offset)%size==rank]
        self.data={'id':np.array([r[0] for r in self.rows],dtype=int),'type':np.array([r[1] for r in self.rows],dtype=int),'x':np.array([r[2] for r in self.rows]).reshape(-1,3),'v':np.array([r[3] for r in self.rows]).reshape(-1,3),'image':np.array([r[4] for r in self.rows],dtype=int),'f':np.zeros((len(self.rows),3))}
    def allrows(self):
        return sorted([r for chunk in comm.allgather(list(zip(*[self.data[k].tolist() for k in ('id','type','x','v','image')]))) for r in chunk])
    def extract_atom(self,k):return self.data[k]
    def extract_setting(self,k):return {'world_size':size,'dimension':3,'molecule_flag':0,'ntypes':2}[k]
    def extract_global(self,k):return {'units':'metal','nlocal':len(self.data['id'])}[k]
    def extract_box(self):return [0]*3,[12]*3,0,0,0,[1]*3,0
    def get_natoms(self):return comm.allreduce(len(self.data['id']))
    def extract_compute(self,*args):return comm.allreduce(float(np.sum(self.data['x']**2)))
    def has_id(self,*args):return False
    def command(self,s):
        if s.startswith('group ') and ' id ' in s:self.group=int(s.split()[-1])
        if s.startswith('delete_atoms'):self.set_rows([r for r in self.allrows() if 'group all' not in s and r[0]!=self.group],1)
        if s.startswith('minimize'):
            rows=self.allrows();self.set_rows([(i,t,(np.array(x)+.05).tolist(),[0.,0.,0.],im) for i,t,x,v,im in rows],1)
    def create_atoms(self,n,ids,types,xyz,**opts):
        xyz=np.array(xyz).reshape(-1,3);v=np.array(opts.get('v',[0.]*(3*n))).reshape(-1,3);im=opts.get('image',[0]*n)
        self.set_rows(self.allrows()+list(zip(ids,types,xyz.tolist(),v.tolist(),im)),2);return n

def main():
    global comm,rank,size
    from mpi4py import MPI
    comm=MPI.COMM_WORLD;rank,size=comm.rank,comm.size
    native='--native' in sys.argv
    if native:
        from lammps import lammps
        lmp=lammps(comm=comm,cmdargs=['-screen','none','-log','none'])
        for cmd in ['units metal','atom_style atomic','boundary p p p','atom_modify map array','region box block 0 12 0 12 0 12','create_box 2 box','create_atoms 1 single 1 1 1','create_atoms 1 single 6 6 6','mass * 1','pair_style zero 3','pair_coeff * *','thermo_style custom step pe press fnorm','run 0']:lmp.command(cmd)
    else:lmp=Backend()
    s=LammpsState(lmp,comm);energy=s.score();saved=s.snapshot()
    rng=SharedRandom(123,s);draw=rng.random();assert len(set(comm.allgather(draw)))==1
    for filled in (False,True):
        if filled:s.insert(3,2,np.array([5.,5.,5.]))
        e=s.score();before=s.snapshot()
        if filled:s.delete(3)
        else:s.insert(3,2,np.array([5.,5.,5.]))
        minimize(s,settings())
        s.restore_snapshot(before,e)
        for k in before:np.testing.assert_allclose(s.snapshot()[k],before[k],rtol=0,atol=1e-8)
        if filled:s.delete(3);s.score()
    for k in saved:np.testing.assert_allclose(s.snapshot()[k],saved[k],rtol=0,atol=1e-8)
    if native:lmp.close()
    if rank==0:print(f'GC {("native" if native else "mock")} collective rollback passed at {size} ranks')

if __name__=='__main__':main()
