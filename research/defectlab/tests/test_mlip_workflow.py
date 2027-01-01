"""Real EMT smoke validation of shared workflow orchestration, no native claim."""
import json, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from ase.build import bulk
from ase.io import write
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src/templates'))
from ase_runtime import run, validate_spec
class WorkflowTests(unittest.TestCase):
    def test_serial_emt(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);(p/'configuration').mkdir()
            a=bulk('Ni','fcc',a=3.52,cubic=True).repeat((2,2,2));a.positions[0]+=[.02,.01,.03]
            write(p/'configuration/structure.data',a,format='lammps-data',atom_style='atomic',masses=True,specorder=['Ni'])
            md=dict(steps=6,dt_fs=.5,temperature_K=300.,tdamp_fs=50.,sample_every=2,seed=42)
            s={'schema':'simsforge.ase-job.v1','backend':{'schema':'simsforge.backend.v1','engine':'ase','potential':'emt','device':'cpu'},
               'type_mapping':['Ni'],'boundary':['p']*3,'threads':1,'method':{'kind':'workflow','validation_only':True,'stages':[
                 {'kind':'minimize','algorithm':'FIRE','steps':100,'fmax_eV_A':.05},
                 {'kind':'nve',**md},{'kind':'npt','pressure_bar':0.,'pdamp_fs':150.,**md},
                 {'kind':'nvt',**md},{'kind':'strain','increments':2,'axis':0,'strain_increment':.005,**md}]}}
            (p/'ase-job.json').write_text(json.dumps(s))
            self.assertEqual(run(p,check=True),0);self.assertFalse((p/'results').exists())
            self.assertEqual(run(p),0)
            r=json.loads((p/'results/summary.json').read_text())
            self.assertEqual(len(r['stages']),5);self.assertEqual(r['status'],'complete')
            self.assertLess(r['stages'][1]['max_nve_energy_drift_eV']/len(a),.001)
            self.assertEqual(len(r['stages'][-1]['curve']),2)
            for x,y in zip(r['stages'],r['stages'][1:]):
                self.assertAlmostEqual(x['stage_final_energy_eV'],y['stage_initial_energy_eV'],places=9)
            s['method']['validation_only']=False
            with self.assertRaises(ValueError):validate_spec(s)
if __name__=='__main__':unittest.main()
