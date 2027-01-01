import json
import os
from pathlib import Path
import tempfile
import unittest
import numpy as np
from .engine import run_state_stage
try:
    from ase import Atoms
    from ase.calculators.emt import EMT
    from ase.build import bulk
    from .ase_state import ASEState
except ImportError:
    Atoms=None

@unittest.skipIf(Atoms is None,'ASE not installed')
class ASEStateTests(unittest.TestCase):
    def state(self, mixed=False):
        atoms=bulk('Ni','fcc',a=3.52,cubic=True).repeat((2,2,2))
        n=len(atoms)
        atoms.set_array('id',np.arange(1,n+1))
        types=np.ones(n,dtype=int)
        if mixed:
            types[::2]=2
            atoms.numbers[::2]=29
        atoms.set_array('type',types)
        atoms.calc=EMT()
        return ASEState(atoms,['Ni','Cu'])

    def spec(self,kind,**kwargs):
        return dict(id='001',kind=kind,attempts=40,temperature_K=500,seed=42,validation_mode=True,snapshot_every=10,**kwargs)

    def test_real_calculator_static_canonical_and_sgc(self):
        for kind,kwargs in [('canonical_swap',{'swap_types':[1,2]}),('sgc_transmute',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':0.}})]:
            with tempfile.TemporaryDirectory() as temp:
                a,b=self.state(True),self.state(True)
                x=Path(temp)/'a';y=Path(temp)/'b'
                initial=a.arrays()
                sa=run_state_stage(a,self.spec(kind,**kwargs),x)
                sb=run_state_stage(b,self.spec(kind,**kwargs),y)
                self.assertEqual((x/'moves.csv').read_bytes(),(y/'moves.csv').read_bytes())
                np.testing.assert_array_equal(initial[0],a.arrays()[0])
                np.testing.assert_allclose(initial[2],a.arrays()[2])
                self.assertAlmostEqual(sa['final_energy_eV'],sb['final_energy_eV'])
                self.assertLess(sa['max_rollback_error_eV'],1e-8)
                self.assertEqual(len(list(x.glob('snapshot_*.dump'))),4)

    def test_real_fixed_site_gc_and_atom_metadata(self):
        state=self.state()
        ids,types,xyz=state.arrays()
        lo,hi,pbc=state.box
        manifest=dict(schema='simsforge.interstitial-sites.v1',bounds=dict(lo=lo.tolist(),hi=hi.tolist()),pbc=pbc.tolist(),
                      host_atom_count=len(ids),host_id_max=int(ids[-1]),sites=[dict(id='I1',position_A=[1.76,1.76,1.76],occupancy=None)])
        prior=Path.cwd()
        with tempfile.TemporaryDirectory() as temp:
            try:
                os.chdir(temp)
                Path('sites.json').write_text(json.dumps(manifest))
                # Strong positive mu makes insertion likely; negative mu removes it.
                pos=self.spec('fixed_site_gcmc',interstitial_type=2,mu_eV=100,site_manifest='sites.json')
                first=run_state_stage(state,pos,'insert')
                self.assertEqual(first['final_interstitials'],1)
                self.assertGreater(first['rollback_count'],0)
                self.assertLess(first['max_rollback_error_eV'],1e-8)
                second=run_state_stage(state,{**pos,'mu_eV':-100},'delete')
                self.assertEqual(second['final_interstitials'],0)
                for actual,expected in zip(state.arrays(),(ids,types,xyz)):np.testing.assert_array_equal(actual,expected)
            finally:
                os.chdir(prior)
