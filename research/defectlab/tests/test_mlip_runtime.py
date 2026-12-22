"""Real CPU smoke tests, no automatic download or untrusted checkpoint load.
Set SIMSFORGE_MACE_TEST_MODEL to an explicitly trusted native model supporting Ni.
"""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest

from ase.build import bulk
from ase.io import write
from src.templates.ase_runtime import run, sha256, validate_spec


class MLIPTests(unittest.TestCase):
    def test_chgnet_boundary_gate(self):
        spec={'schema':'simsforge.ase-job.v1','backend':{'schema':'simsforge.backend.v1',
              'engine':'ase','potential':'chgnet','device':'cpu','model_name':'0.3.0'},
              'boundary':['p','p','f'],'threads':1,'method':{'kind':'energy'}}
        with self.assertRaisesRegex(ValueError,'fully periodic'):
            validate_spec(spec)

    def prepare(self, root, backend):
        (root/'configuration').mkdir()
        x=bulk('Ni','fcc',a=3.55,cubic=True).repeat((2,2,2))
        x.positions[0]+=[.08,.07,.05]
        write(root/'configuration/structure.data',x,format='lammps-data',atom_style='atomic',masses=True,specorder=['Ni'])
        spec={'schema':'simsforge.ase-job.v1','backend':{'schema':'simsforge.backend.v1',
              'engine':'ase','device':'cpu',**backend},'type_mapping':['Ni'],'boundary':['p']*3,'threads':1,
              'method':{'kind':'minimize','algorithm':'FIRE','fmax_eV_A':.07,'steps':200}}
        (root/'ase-job.json').write_text(json.dumps(spec))
        return spec

    def validate_relaxation(self, root):
        self.assertEqual(run(root,check=True),0)
        self.assertFalse((root/'results').exists())
        self.assertEqual(run(root),0)
        result=json.loads((root/'results/summary.json').read_text())
        self.assertEqual(result['status'],'complete')
        self.assertLess(result['final_energy_eV'],result['initial_energy_eV'])
        self.assertLessEqual(result['relaxation']['achieved_fmax_eV_A'],.07)
        return result

    @unittest.skipUnless(importlib.util.find_spec('chgnet'),'CHGNet not installed')
    def test_chgnet_real_bulk(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);self.prepare(root,{'potential':'chgnet','model_name':'0.3.0'})
            result=self.validate_relaxation(root)
            self.assertEqual(len(result['backend']['model_weights_sha256']),64)

    @unittest.skipUnless(os.environ.get('SIMSFORGE_MACE_TEST_MODEL') and importlib.util.find_spec('mace'),
                         'Supply an explicitly trusted MACE model')
    def test_mace_real_bulk(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'potentials').mkdir()
            file=root/'potentials/mace.model'
            shutil.copyfile(os.environ['SIMSFORGE_MACE_TEST_MODEL'],file)
            self.prepare(root,{'potential':'mace','model_file':'potentials/mace.model',
                               'model_sha256':sha256(file),'original_model_name':'validation.model'})
            result=self.validate_relaxation(root)
            self.assertEqual(result['backend']['model_sha256'],sha256(file))
            self.assertIn(result['backend']['dtype'],('torch.float32','torch.float64'))
