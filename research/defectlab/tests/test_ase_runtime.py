import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from ase.build import bulk
from ase.io import write, read
from ase.calculators.emt import EMT
from src.templates.ase_runtime import ASEAdapter, load_structure, run, validate_spec, single_driver


class ASEBridgeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        (self.root/'configuration').mkdir()
        self.data = self.root/'configuration/structure.data'
        self.data.write_text('''Atomic data

3 atoms
2 atom types

-2 8 xlo xhi
-4 6 ylo yhi
1 11 zlo zhi

Masses

1 1.008
2 2.0

Atoms # atomic

7 1 0 0 3
3 2 2 1 4
11 1 4 2 5
''')

    def test_mapping_ids_origin_fixed_and_boundary(self):
        a = load_structure(self.data, ['Ni','Al'], ['p','f','p'], [7])
        self.assertEqual(a.get_chemical_symbols(), ['Al','Ni','Ni'])
        np.testing.assert_array_equal(a.arrays['id'], [3,7,11])
        np.testing.assert_array_equal(a.arrays['type'], [2,1,1])
        np.testing.assert_allclose(a.positions, [[4,5,3],[2,4,2],[6,6,4]])
        np.testing.assert_array_equal(a.pbc, [1,0,1])
        np.testing.assert_array_equal(a.constraints[0].get_indices(), [1])
        with self.assertRaises(ValueError):
            load_structure(self.data, ['Ni','Al'], ['p','m','p'])
        with self.assertRaises(ValueError):
            load_structure(self.data, ['Ni'], ['p','f','p'])

    def spec(self):
        return {'schema':'simsforge.ase-job.v1','backend':{'schema':'simsforge.backend.v1',
                'engine':'ase','potential':'emt','device':'cpu'},'type_mapping':['Ni'],
                'boundary':['p']*3,'threads':1,'method':{'kind':'minimize','algorithm':'FIRE',
                'fmax_eV_A':.03,'steps':250}}

    def test_real_emt_energy_relax_and_results(self):
        a=bulk('Ni','fcc',a=3.52,cubic=True).repeat((2,2,2))
        a.positions[0] += [.15,.05,.1]
        write(self.data, a, format='lammps-data', atom_style='atomic', masses=True, specorder=['Ni'])
        spec=self.spec()
        (self.root/'ase-job.json').write_text(json.dumps(spec))
        self.assertEqual(run(self.root, check=True), 0)
        self.assertFalse((self.root/'results').exists())
        self.assertEqual(run(self.root),0)
        result=json.loads((self.root/'results/summary.json').read_text())
        self.assertEqual(result['status'],'complete')
        self.assertLess(result['final_energy_eV'], result['initial_energy_eV'])
        b=read(self.root/'results/final.extxyz')
        self.assertEqual(len(b),len(a))
        np.testing.assert_array_equal(b.arrays['id'], np.arange(1,len(a)+1))
        with self.assertRaises(FileExistsError):
            run(self.root)

    def test_fail_closed(self):
        spec=self.spec()
        spec['method']['kind']='mc'
        with self.assertRaises(ValueError):
            validate_spec(spec)
        with patch.dict('os.environ', {'OMPI_COMM_WORLD_SIZE':'4'}):
            with self.assertRaises(ValueError):
                single_driver()

if __name__=='__main__':
    unittest.main()
