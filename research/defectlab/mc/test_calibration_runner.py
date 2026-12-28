"""Policy checks for the job-to-bulk calibration binding (no LAMMPS needed)."""
import copy
import unittest
from .calibration_runner import bind_config, configure_statistics_sampling

class Binding(unittest.TestCase):
    def setUp(self):
        self.raw={'schema':'simsforge.sgc-calibration-input.v1','active_types':[2,1], 'reference_type':2,
                  'target_fractions':{'2':.8,'1':.2},'temperature_K':900,'composition_tolerance':.01}
        self.d={'structure':{'boundary':['p']*3,'atom_style':'atomic'},
                'potential':{'manual':{'atom_type_mapping':['Al','Ni']}}}

    def test_bulk_mapping_and_blocks(self):
        bound=bind_config(self.raw,self.d,{'geometry':'bulk'})
        self.assertEqual(bound['element_by_type'],{'1':'Al','2':'Ni'})
        self.assertEqual(bound['sampling']['replicas'],2)
        self.assertEqual(bound['block_samples'],3)
        self.assertEqual(configure_statistics_sampling(bound,4000),200)
        self.assertEqual(bound['block_samples'],60)

    def test_wrong_ensemble_or_nonbulk(self):
        with self.assertRaisesRegex(ValueError,'fixed-volume'):
            bind_config({**self.raw,'ensemble':'NPT'},self.d,{'geometry':'bulk'})
        with self.assertRaisesRegex(ValueError,'not a bicrystal'):
            bind_config(self.raw,self.d,{'geometry':'bicrystal'})
        with self.assertRaisesRegex(ValueError,'explicitly'):
            bind_config(self.raw,self.d,{})
        self.assertEqual(bind_config({**self.raw,'confirm_manual_bulk':True},self.d,{})['reference_type'],2)
        with self.assertRaisesRegex(ValueError,'periodic'):
            d=copy.deepcopy(self.d);d['structure']['boundary'][2]='m'
            bind_config(self.raw,d,{'geometry':'bulk'})

    def test_target_or_sampling_is_invalid(self):
        with self.assertRaisesRegex(ValueError,'positive active-species fractions'):
            bind_config({**self.raw,'target_fractions':{'1':0,'2':1}},self.d,{'geometry':'bulk'})
        short=bind_config({**self.raw,'sampling':{'production_sweeps':8}},self.d,{'geometry':'bulk'})
        self.assertEqual(short['sampling']['production_sweeps'],8) # accepted; optimizer refuses insufficient data
        with self.assertRaisesRegex(ValueError,'distinct chemical element'):
            d=copy.deepcopy(self.d);d['potential']['manual']['atom_type_mapping']=['Ni','Ni']
            bind_config(self.raw,d,{'geometry':'bulk'})
