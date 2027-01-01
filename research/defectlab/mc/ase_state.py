"""ASE atomic state for the shared static MC kernels.

Not exposed in production until calculator-specific MC validation passes.
The adapter presents global Cartesian coordinates (including the source
LAMMPS origin) and maintains explicit IDs/types, even for duplicate symbols.
"""
from importlib import metadata
import time
from pathlib import Path
import numpy as np
from .engine import AtomicState, require


class ASEState(AtomicState):
    def __init__(self, atoms, type_mapping, masses=None):
        from ase.data import atomic_numbers, atomic_masses
        self.atoms = atoms
        self.rank,self.size,self.comm=0,1,None
        self.numbers=np.array([atomic_numbers[s] for s in type_mapping],dtype=int)
        self.ntypes=len(self.numbers)
        self.type_masses=np.asarray(masses if masses is not None else atomic_masses[self.numbers],dtype=float)
        self.origin=np.asarray(atoms.info.get('simsforge_origin_A',[0,0,0]),dtype=float)
        require(self.type_masses.shape==(self.ntypes,) and np.all(np.isfinite(self.type_masses)) and np.all(self.type_masses>0),'Invalid type masses')
        require(atoms.calc is not None,'Attach an ASE calculator first')
        self.box=self.read_box()
        self.initialize_audit()
        self.arrays()

    def read_box(self):
        cell=self.atoms.cell.array
        require(np.isfinite(cell).all() and np.allclose(cell,np.diag(np.diag(cell)),atol=1e-12,rtol=0)
                and np.all(np.diag(cell)>0),'Static MC requires orthogonal invariant box')
        return self.origin.copy(),self.origin+np.diag(cell),self.atoms.pbc.copy()

    def arrays(self):
        ids=np.asarray(self.atoms.arrays['id'])
        types=np.asarray(self.atoms.arrays['type'])
        order=np.argsort(ids)
        require(len(ids)>0 and ids.dtype.kind in 'iu' and types.dtype.kind in 'iu' and len(np.unique(ids))==len(ids)
                and np.all(ids>0) and np.all((types>0)&(types<=self.ntypes))
                and np.array_equal(self.atoms.numbers,self.numbers[types-1])
                and np.isfinite(self.atoms.positions).all(),'Invalid ASE atom IDs, types or positions')
        return ids[order].copy(),types[order].copy(),self.atoms.positions[order]+self.origin

    def _index(self,atom_id):
        found=np.flatnonzero(self.atoms.arrays['id']==atom_id)
        require(len(found)==1,f'Cannot locate ASE atom {atom_id}')
        return int(found[0])

    def score(self):
        self.assert_box()
        started=time.perf_counter()
        e=float(self.atoms.get_potential_energy())
        self.score_calls+=1;self.score_seconds+=time.perf_counter()-started
        require(np.isfinite(e),'Nonfinite ASE total energy')
        self.dirty_energy=False
        return e

    def _types(self,indices,labels):
        indices=np.asarray(indices,dtype=int); labels=np.asarray(labels,dtype=int)
        require(np.all((labels>0)&(labels<=self.ntypes)),'Invalid new type')
        velocities=self.atoms.get_velocities()
        self.atoms.arrays['type'][indices]=labels
        self.atoms.numbers[indices]=self.numbers[labels-1]
        masses=self.atoms.get_masses();masses[indices]=self.type_masses[labels-1]
        self.atoms.set_masses(masses)
        if velocities is not None:self.atoms.set_velocities(velocities)

    def assign_types(self,ids,labels):
        order=np.argsort(self.atoms.arrays['id'])
        require(np.array_equal(self.atoms.arrays['id'][order],ids),'Composition assignment ID mismatch')
        self._types(order,labels)

    def swap(self,a,b):
        indices=[self._index(a),self._index(b)]
        self._types(indices,self.atoms.arrays['type'][indices[::-1]].copy())

    def transmute(self,atom_id,old_type,new_type):
        i=self._index(atom_id)
        require(self.atoms.arrays['type'][i]==old_type,'Stale atom type')
        self._types([i],[new_type])

    def move_atom(self,atom_id,position):
        self.atoms.positions[self._index(atom_id)]=np.asarray(position)-self.origin

    def read_atom(self,atom_id):
        i=self._index(atom_id)
        velocity=self.atoms.get_velocities()
        return {'x':(self.atoms.positions[i]+self.origin).tolist(),'v':velocity[i].tolist() if velocity is not None else [0.,0.,0.], 'image':[0]}

    def insert(self,atom_id,atom_type,xyz,old=None):
        from ase import Atom
        require(atom_id not in self.atoms.arrays['id'] and 1<=atom_type<=self.ntypes,'Invalid inserted atom ID/type')
        position=np.asarray(old['x'] if old else xyz)-self.origin
        velocity=np.asarray(old['v'] if old else [0.,0.,0.])
        self.atoms.append(Atom(symbol=int(self.numbers[atom_type-1]),position=position,mass=self.type_masses[atom_type-1],momentum=velocity*self.type_masses[atom_type-1]))
        self.atoms.arrays['id'][-1]=atom_id
        self.atoms.arrays['type'][-1]=atom_type

    def delete(self,atom_id):
        i=self._index(atom_id)
        require(not any(i in c.get_indices() for c in self.atoms.constraints),'Cannot delete frozen atom')
        del self.atoms[i]

    def validate_relaxation(self):
        raise ValueError('Relaxation-assisted ASE MC requires separate validation.')

    def write_snapshot(self,path):
        ids,types,xyz=self.arrays()
        lo,hi,pbc=self.read_box()
        with Path(path).open('x') as file:
            file.write(f'ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{len(ids)}\nITEM: BOX BOUNDS '+ ' '.join('pp' if p else 'ff' for p in pbc)+'\n')
            for a,b in zip(lo,hi):file.write(f'{a:.16g} {b:.16g}\n')
            file.write('ITEM: ATOMS id type x y z\n')
            for i,t,q in zip(ids,types,xyz):file.write(f'{i} {t} '+' '.join(f'{v:.16g}' for v in q)+'\n')

    def version_metadata(self):
        return {'backend':'ase','ase_version':metadata.version('ase'),'calculator':type(self.atoms.calc).__name__}
