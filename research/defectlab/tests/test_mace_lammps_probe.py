import unittest
import tempfile
import json
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
spec=spec_from_file_location('mace_lammps_probe',Path(__file__).resolve().parents[1]/'scripts/mace_lammps_probe.py')
probe=module_from_spec(spec);spec.loader.exec_module(probe)
command,input_deck=probe.command,probe.input_deck

class MaceNativeDeckTests(unittest.TestCase):
    def test_original(self):
        s=input_deck('original',['Ni','Al'],['p','p','p'])
        self.assertIn('atom_modify map yes\nnewton on',s)
        self.assertIn('pair_style mace no_domain_decomposition\npair_coeff * * model.pt Ni Al',s)
        self.assertIn('run 0',s)
        self.assertEqual(command('lmp','original','cpu'),['lmp','-in','probe.in','-log','probe.log'])
    def test_mliap(self):
        self.assertIn('pair_style mliap unified model.pt 0\npair_coeff * * Ni Al',
                      input_deck('mliap',['Ni','Al'],['p','p','p']))
        self.assertIn('kokkos',command('lmp','mliap','cuda'))
        with self.assertRaises(ValueError):
            command('lmp','mliap','cpu')
    def test_wrong_mapping(self):
        with self.assertRaises(ValueError):
            input_deck('original',['Ni\nrun 100'],['p','p','p'])
        with self.assertRaises(ValueError):
            input_deck('original',['Ni'],['p','m','p'])
    def test_force_comparison_identity_and_tolerance(self):
        with tempfile.TemporaryDirectory() as d:
            r=Path(d);a=r/'ase';a.mkdir()
            native={'structure_sha256':'equal','elements':['Ni'],'boundary':['p']*3,'energy_eV':-3.0}
            summary={'schema':'simsforge.ase-result.v1','status':'complete','method':{'kind':'energy'},
                     'backend':{'potential':'mace','structure_sha256':'equal','model_sha256':'original'},
                     'atom_count':1,'final_energy_eV':-3.001,'type_mapping':['Ni'],'boundary':['p']*3}
            (a/'summary.json').write_text(json.dumps(summary))
            (a/'forces.csv').write_text('atom_id,fx_eV_A,fy_eV_A,fz_eV_A\n7,0.1,0,0\n')
            (r/'forces.dump').write_text('ITEM: ATOMS id type x y z fx fy fz\n7 1 0 0 0 0.101 0 0\n')
            self.assertTrue(probe.compare_with_ase(native,r,a,.01,.01)['passed'])
            self.assertFalse(probe.compare_with_ase(native,r,a,.0001,.0001)['passed'])
            with self.assertRaises(ValueError):
                probe.compare_with_ase({**native,'boundary':['p','p','f']},r,a,.01,.01)
