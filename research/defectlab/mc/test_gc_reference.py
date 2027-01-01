"""GC reference algebra and transactional relaxation tests; optional native test."""
import math
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from .engine import LammpsState, FixedSites, trial_score, KB_EV_K
from .gc_reference import chemical_potential, bulk_geometry, settings, minimize, source_masses

class FakeNumpy:
    def __init__(self,lmp): self.lmp=lmp
    def extract_atom(self,k): return self.lmp.data[k]

class FakeLammps:
    """Arrays deliberately reorder on topology changes, as real LAMMPS may."""
    def __init__(self):
        self.data={'id':np.array([2,1]),'type':np.array([1,1]),
                   'x':np.array([[3.,3.,3.],[1.,1.,1.]]),'v':np.array([[.1,.2,.3],[.4,.5,.6]]),
                   'image':np.array([54,53]),'f':np.zeros((2,3))}
        self.numpy=FakeNumpy(self)
        self.commands=[]
        self.group=None
        self.nonconverged=False
    def extract_setting(self,k): return {'world_size':1,'dimension':3,'molecule_flag':0,'ntypes':2}[k]
    def extract_global(self,k): return {'units':'metal','nlocal':len(self.data['id'])}[k]
    def extract_box(self): return [0]*3,[10]*3,0,0,0,[1]*3,0
    def get_natoms(self): return len(self.data['id'])
    def extract_compute(self,*args): return float(np.sum(self.data['x']**2))
    def get_thermo(self,k): return 0.
    def has_id(self,*args): return False
    def command(self,cmd):
        self.commands.append(cmd)
        if cmd.startswith('minimize'):
            self.data['x'][:]+=.05
            self.data['f'][:]=1 if self.nonconverged else 0
            self.data['v'][:]=0
        elif cmd.startswith('group ') and ' id ' in cmd: self.group=int(cmd.split()[-1])
        elif cmd.startswith('delete_atoms'):
            keep=self.data['id']!=self.group
            self.data={k:v[keep][::-1].copy() for k,v in self.data.items()}
    def create_atoms(self,n,ids,types,xyz,**opts):
        values={'id':ids,'type':types,'x':[xyz],'v':[opts.get('v',[0]*3)],'image':opts.get('image',[0]),'f':[[0]*3]}
        self.data={k:np.concatenate((v,np.asarray(values[k],dtype=v.dtype)),axis=0)[::-1].copy() for k,v in self.data.items()}
        return 1

class ReferenceTests(unittest.TestCase):
    def test_site_fraction_and_units(self):
        E0,T=-1.4,600
        mu,theta,x=chemical_potential(E0,T,1000,'ppm',3)
        self.assertAlmostEqual(x,.001)
        self.assertAlmostEqual(theta,.001/(3*.999))
        self.assertAlmostEqual(mu,E0+KB_EV_K*T*math.log(theta/(1-theta)))
        self.assertEqual((mu,theta,x),chemical_potential(E0,T,.1,'at%',3))
        for v in (0,-1,100,999):
            with self.assertRaises(RuntimeError):chemical_potential(E0,T,v,'at%',1)
    def test_geometry_and_sites(self):
        for lattice,n in [('FCC',4),('BCC',2),('HCP',4)]:
            for family in ('oct','tet'):
                xyz,dims,frac,m,reps=bulk_geometry(dict(lattice=lattice,a_A=3,c_over_a=1.633,site_family=family))
                self.assertEqual(len(xyz),n*np.prod(reps))
                self.assertTrue(np.all(dims>=20))
                self.assertTrue(np.all((xyz>=0)&(xyz<dims)))
                self.assertTrue(np.min(np.linalg.norm(xyz-frac*dims,axis=1))>.5)
                self.assertEqual(m,(3 if lattice=='BCC' else 1)*(2 if family=='tet' else 1))
    def test_settings(self):
        self.assertEqual(settings()['algorithm'],'cg')
        self.assertEqual(settings()['ftol_eV_A'],1e-2)
        self.assertEqual(settings({'ftol_eV_A':1e-6})['ftol_eV_A'],1e-6)
        for bad in ({'algorithm':'fire'},{'ftol_eV_A':0},{'max_iterations':2.5},{'etol':float('nan')}):
            with self.assertRaises(RuntimeError):settings(bad)
    def test_masses(self):
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/'structure.data'
            f.write_text('test\n\nMasses\n\n1 55.845 # Fe\n2 58.933 # Co\n3 15.999 # O\n\nAtoms # atomic\n\n1 1 0 0 0\n')
            self.assertEqual(source_masses(f),{1:55.845,2:58.933,3:15.999})
    def test_full_rollback_insertion_and_deletion(self):
        state=LammpsState(FakeLammps());state.relaxation=settings()
        for filled in (False,True):
            if filled: state.insert(3,2,np.array([5.,5.,5.]))
            saved=state.snapshot(); energy=state.score()
            if filled: state.delete(3)
            else: state.insert(3,2,np.array([5.,5.,5.]))
            trial=trial_score(state,saved,energy)
            self.assertNotEqual(trial,energy)
            state.restore_snapshot(saved,energy)
            for k in saved:np.testing.assert_array_equal(state.snapshot()[k],saved[k])
        self.assertEqual(state.rollback_count,2)
        self.assertEqual(state.relaxation_calls,2)
    def test_nonconvergence_aborts_after_rollback(self):
        state=LammpsState(FakeLammps());state.relaxation=settings()
        saved=state.snapshot();energy=state.score();state.insert(3,2,np.array([5.,5.,5.]))
        state.lmp.nonconverged=True
        with self.assertRaisesRegex(RuntimeError,'convergence not verified'):trial_score(state,saved,energy)
        for k in saved:np.testing.assert_array_equal(state.snapshot()[k],saved[k])
    def test_volume_command_is_reference_only(self):
        lmp=FakeLammps();state=LammpsState(lmp)
        minimize(state,settings(),volume=True)
        self.assertIn('fix sf_gc_box all box/relax iso 0.0 vmax 0.001',lmp.commands)
        self.assertIn('unfix sf_gc_box',lmp.commands)
        lmp.commands.clear();minimize(state,settings())
        self.assertFalse(any('box/relax' in c for c in lmp.commands))

if __name__=='__main__':unittest.main()
