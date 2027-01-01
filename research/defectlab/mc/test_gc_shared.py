import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from .gc_reference import (identity,digest,ensure_prepared,prepared_evidence,condition_report,verify_evidence,bulk_geometry)
from .gc_condition_runner import tasks
from .launcher import reference_command, driver_command
import sys

class SharedTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        for folder in ('configuration','sims_file','potentials','results'):(self.root/folder).mkdir()
        self.design={'potential':{'manual':{'atom_type_mapping':['Fe','O']}}}
        self.stage={'id':'001','kind':'fixed_site_gcmc','interstitial_type':2,'temperature_K':600,
            'bulk_reference':dict(parent_type=1,parent_element='Fe',interstitial_element='O',lattice='BCC',a_A=2.86,site_family='oct',concentration=100,unit='ppm')}
        (self.root/'configuration/metadata.json').write_text(json.dumps(dict(parent_element='Fe',parent='BCC',lattice_parameter=2.86)))
        (self.root/'configuration/structure.data').write_text('example\nMasses\n\n1 55.845\n2 15.999\n\nAtoms\n')
        (self.root/'sims_file/potential.mod').write_text('pair_style zero 5\npair_coeff * *\n')
        (self.root/'potentials/dummy').write_text('test')
        (self.root/'config.json').write_text(json.dumps({'design':self.design,'job':{'nodes':1,'mpi_processes_per_node':8}}))
        self.changed={**self.stage,'temperature_K':900,'bulk_reference':{**self.stage['bulk_reference'],'concentration':200}}
        (self.root/'sims_file/mc_plan.json').write_text(json.dumps({'stages':[self.stage,self.changed]}))
    def evidence(self,fac,stage,design,root):
        i=identity(stage,design,root)
        evidence={**i['reference'],'schema':'simsforge.gc-bulk-reference.v1','identity':i,'reference_id':digest(i),
            **{k:i[k] for k in ('host_atoms','repeats','site_multiplicity','minimization','pressure_tolerance_bar','potential_sha256')},
            'bulk':dict(energy_eV=-100.,force_norm_eV_A=0.,pressure_bar=0.,volume_A3=100.),
            'inserted':dict(energy_eV=-101.,force_norm_eV_A=0.,pressure_bar=0.,volume_A3=101.),
            'E0_eV':-1.,'site_seed_displacement_A':0.,'site_seed_warning':False,'lammps_version':20250722}
        evidence['evidence_sha256']=digest(evidence);return evidence
    def test_once_two_conditions_array_replica_reuse(self):
        with patch('mc.gc_reference.resolve',side_effect=self.evidence) as mock:
            ensure_prepared(self.root,factory=object())
            ensure_prepared(self.root,allow_create=False)
            self.assertEqual(mock.call_count,1)
        a=prepared_evidence(self.root,self.stage,self.design)
        b=prepared_evidence(self.root,self.changed,self.design)
        self.assertEqual(a,b)
        self.assertEqual(a['reference_id'],b['reference_id'])
        self.assertNotEqual(condition_report(a,self.stage)['mu_eV'],condition_report(b,self.changed)['mu_eV'])
        self.assertTrue(3500<=a['host_atoms']<=4500)
        (self.root/'potentials/dummy').write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'missing'):prepared_evidence(self.root,self.stage,self.design)
    def test_compatible_library_candidate_reused(self):
        evidence=self.evidence(None,self.stage,self.design,self.root)
        (self.root/'configuration/gc-reference-candidates.json').write_text(json.dumps([evidence]))
        class Runtime:
            def version(self):return 20250722
            def close(self):pass
        with patch('mc.gc_reference.resolve') as compute:
            ensure_prepared(self.root,factory=lambda **kw:Runtime())
            compute.assert_not_called()
        self.assertEqual(prepared_evidence(self.root,self.stage,self.design),evidence)
    def test_reference_tolerance_identity(self):
        current=identity(self.stage,self.design,self.root)
        old_stage={**self.stage,'gc_minimization':{'ftol_eV_A':1e-6}}
        old=identity(old_stage,self.design,self.root)
        self.assertEqual(current['minimization']['ftol_eV_A'],1e-2)
        self.assertEqual(old['minimization']['ftol_eV_A'],1e-6)
        self.assertNotEqual(digest(current),digest(old))
        evidence=self.evidence(None,old_stage,self.design,self.root)
        with self.assertRaises(RuntimeError):verify_evidence(evidence,current)

    def test_tamper_and_legacy_reference(self):
        i=identity(self.stage,self.design,self.root)
        v=self.evidence(None,self.stage,self.design,self.root)
        v['E0_eV']=2
        with self.assertRaisesRegex(RuntimeError,'checksum'):verify_evidence(v,i)
        v['evidence_sha256']=digest({k:x for k,x in v.items() if k!='evidence_sha256'})
        with self.assertRaisesRegex(RuntimeError,'energy mismatch'):verify_evidence(v,i)
    def test_array_missing_does_not_compute(self):
        with patch('mc.gc_reference.resolve') as compute:
            with self.assertRaisesRegex(RuntimeError,'missing'):ensure_prepared(self.root,allow_create=False)
            compute.assert_not_called()
    def test_hpc_reference_uses_production_launcher_with_one_rank(self):
        config=json.loads((self.root/'config.json').read_text())
        config['job'].update(environment='hpc',mc_mpi_launcher='mpirun --bind-to core -np {ranks}')
        (self.root/'config.json').write_text(json.dumps(config))
        self.assertEqual(reference_command(self.root),['mpirun','--bind-to','core','-np','1',sys.executable,'-m','mc.gc_reference'])
        self.assertEqual(driver_command(self.root)[:5],['mpirun','--bind-to','core','-np','8'])
        config['job'].update(mc_mpi_launcher='srun --mpi=pmix -n {ranks}')
        (self.root/'config.json').write_text(json.dumps(config))
        self.assertEqual(reference_command(self.root)[:4],['srun','--mpi=pmix','-n','1'])
    def test_task_count(self):
        m={'schema':'simsforge.gc-study.v1','replicas':5,'conditions':[{'id':f'C{i:03}','researchStudy':{'replicas':[{}]*5}} for i in range(1,5)]}
        self.assertEqual(len(list(tasks(m))),20)

if __name__=='__main__':unittest.main()
