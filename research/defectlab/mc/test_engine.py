"""Run from simsForge root: python -m unittest -v mc.test_engine."""
import csv
import random
import json
import math
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from mc.execute_plan import sgc_element_metadata
from mc.engine import KB_EV_K, StageError, SemiGrandCanonical, _neighbors, log_acceptance, run_stage

try:
    from lammps import lammps
except ImportError:
    lammps = None


class PureTests(unittest.TestCase):
    def test_empty_gc_species_label_uses_declared_type(self):
        design = {'potential': {'manual': {'atom_type_mapping': ['Co', 'Fe', 'O']}}}
        self.assertEqual(sgc_element_metadata({'kind':'fixed_site_gcmc','interstitial_type':3}, design), {'element_by_type': {'3':'O'}})
        self.assertEqual(sgc_element_metadata({'kind':'hybrid_sgc_gcmc','active_types':[1,2],'interstitial_type':3}, design), {'element_by_type': {'1':'Co','2':'Fe','3':'O'}})
        self.assertEqual(sgc_element_metadata({'kind':'canonical_swap','swap_types':[1,2]}, design), {'element_by_type': {'1':'Co','2':'Fe'}})

    def test_stage_element_mapping_uses_exported_potential_order(self):
        design = {'potential': {'manual': {'atom_type_mapping': ['Ni', 'NULL', 'Al']}}}
        stage = {'active_types': [3, 1]}
        self.assertEqual(sgc_element_metadata(stage, design), {'element_by_type': {'3': 'Al', '1': 'Ni'}})
        for bad in ({}, {'active_types': [1, 2]}, {'active_types': [0, 3]}, {'active_types': [1, 4]}):
            self.assertEqual(sgc_element_metadata(bad, design), {})
        self.assertEqual(sgc_element_metadata(stage, {}), {})

    def test_energy_and_chemical_potential_signs(self):
        T, mu = 1000.0, -2.0
        self.assertAlmostEqual(log_acceptance(.3, 0, mu, T), -.3/(KB_EV_K*T))
        self.assertEqual(log_acceptance(-.3,0,mu,T),0)
        up = log_acceptance(-1.8,1,mu,T)
        self.assertAlmostEqual(up,-.2/(KB_EV_K*T))
        self.assertEqual(log_acceptance(1.8,-1,mu,T),0)

    def test_conflicts_honor_periodic_faces(self):
        xyz = np.array([[.25,5,5],[9.75,5,5],[4,5,5]])
        lo, hi = np.zeros(3), np.ones(3)*10
        self.assertEqual(_neighbors(xyz,lo,hi,[True,False,False],1),({1},{0},set()))
        self.assertEqual(_neighbors(xyz,lo,hi,[False,False,False],1),(set(),set(),set()))
        xyz[1]=xyz[0]
        with self.assertRaisesRegex(StageError,'Duplicate fixed sites'):
            _neighbors(xyz,lo,hi,[True,False,False],0)


class IdealLattice:
    """Independent zero-potential backend: one mobile label and a spectator."""

    def __init__(self):
        self.ntypes=9
        self.ids=np.array([1,4])
        self.types=np.array([4,9])
        self.positions=np.array([[0.,1.,2.],[3.,4.,5.]])
        self.audits=0
        self.rollbacks=0
        self.rank=0
        self.validation=True

    def arrays(self):
        return self.ids.copy(),self.types.copy(),self.positions.copy()

    def score(self):
        return 0.

    def check_positions(self,xyz,expected):
        np.testing.assert_array_equal(xyz,expected)

    def check_rollback(self,restored,expected):
        if restored!=expected: raise AssertionError('Rollback changed the ideal energy.')
        self.rollbacks+=1

    def rejected_trial(self,energy):
        self.check_rollback(self.score(),energy)

    def transmute(self,atom_id,old,new):
        i=np.where(self.ids==atom_id)[0][0]
        if self.types[i]!=old: raise AssertionError('Transmutation used a stale atom type.')
        self.types[i]=new


class SemiGrandTests(unittest.TestCase):
    def spec(self):
        return {'id':'sgc','kind':'sgc_transmute','active_types':[4,1,3,2,8,7,5,6],'reference_type':4,
                'delta_mu_eV':{'1':-.084,'2':.021,'3':-.013,'4':0,'5':.034,'6':.003,'7':-.039,'8':.075},
                'temperature_K':440,'attempts':24000,'seed':37}

    def test_sgc_detailed_balance_with_asymmetric_relative_potentials(self):
        T=630.
        for ea,eb,mua,mub in [(0.4,0.1,-0.04,0.06),(-1.7,-1.6,0.,.25),(-1.8,-1.52,.2,-.003)]:
            e=eb-ea
            mu=mub-mua
            lab=log_acceptance(e,1,mu,T)
            lba=log_acceptance(-e,1,-mu,T)
            self.assertAlmostEqual(lab-lba,-(e-mu)/(KB_EV_K*T),places=13)

    def test_eight_active_species_sample_ideal_multinomial_and_preserve_spectator(self):
        backend=IdealLattice()
        spec=self.spec()
        rng=random.Random(spec['seed'])
        sampler=SemiGrandCanonical(backend,spec)
        observed=dict.fromkeys(range(1,10),0)
        pair_counts={}
        accepts=0
        for attempt in range(1,spec['attempts']+1):
            _,row=sampler.trial(attempt,0.,math.log(rng.random()),rng,spec['temperature_K'])
            self.assertEqual(row[1],1)
            self.assertNotEqual(row[2],row[3])
            self.assertNotEqual(row[3],9)
            accepts+=(row[5]=='accepted')
            pair_counts[row[2],row[3]]=pair_counts.get((row[2],row[3]),0)+1
            observed[int(backend.types[0])]+=1
            observed[9]+=1
        self.assertEqual(int(backend.types[1]),9)
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            summary=sampler.finish(out)
            with (out/'species_audit.csv').open() as handle:
                species=list(csv.DictReader(handle))
            with (out/'transition_audit.csv').open() as handle:
                pairs=list(csv.DictReader(handle))
        self.assertEqual(summary['type_populations_initial']['4'],1)
        self.assertEqual(summary['type_populations_initial']['8'],0)
        self.assertEqual(summary['type_populations_final']['9'],1)
        self.assertEqual(summary['accepted_transmutations'],accepts)
        self.assertEqual(summary['rejected_transmutations'],backend.rollbacks)
        self.assertEqual(len(pair_counts),56)
        self.assertEqual({(int(q['old_type']),int(q['new_type'])):int(q['attempts']) for q in pairs},pair_counts)
        self.assertEqual(len(species),9)
        boltz=np.exp(np.array([spec['delta_mu_eV'][str(t)] for t in range(1,9)])/(KB_EV_K*spec['temperature_K']))
        boltz/=boltz.sum()
        for t in range(1,10):
            f=observed[t]/spec['attempts']
            self.assertAlmostEqual(summary['mean_post_attempt_type_populations'][str(t)],f,places=12)
            self.assertAlmostEqual(float(species[t-1]['mean_post_attempt_count']),f,places=12)
            self.assertAlmostEqual(f,boltz[t-1] if t<9 else 1,delta=.017)
            self.assertGreater(observed[t],0)

    def test_reject_mismatched_reference_chemical_potential_and_active_set(self):
        spec=self.spec()
        mutations=[{'active_types':[1]}, {'active_types':[4,4]}, {'active_types':[4,10]},
                   {'reference_type':9}, {'delta_mu_eV':{**spec['delta_mu_eV'],'4':.05}},
                   {'delta_mu_eV':{**spec['delta_mu_eV'],'9':0}},
                   {'delta_mu_eV':{t:v for t,v in spec['delta_mu_eV'].items() if t!='8'}}]
        for change in mutations:
            with self.subTest(change=change),self.assertRaises(StageError):
                SemiGrandCanonical(IdealLattice(),{**spec,**change})
        with self.assertRaisesRegex(StageError,'at least one substitutional'):
            SemiGrandCanonical(IdealLattice(),{**spec,'active_types':[1,2],'reference_type':1,
                                               'delta_mu_eV':{'1':0,'2':.01}})


@unittest.skipIf(lammps is None, 'LAMMPS Python wrapper not installed')
class LammpsTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.cwd=Path.cwd()
        self.addCleanup(os.chdir,self.cwd)
        os.chdir(self.temp.name)
        try:
            self.lmp=lammps(cmdargs=['-screen','none','-log','none'])
        except OSError as e:
            self.skipTest(f'LAMMPS shared library unavailable: {e}')
        self.addCleanup(self.lmp.close)
        self.lmp.commands_string('''
units metal
atom_style atomic
boundary p p p
region box block 0 12 0 12 0 12 units box
create_box 2 box
create_atoms 1 single 3 3 3 units box
create_atoms 1 single 9 9 9 units box
mass 1 58.6934
mass 2 1.008
pair_style zero 4.0
pair_coeff * *
thermo_style custom step atoms pe
thermo_modify norm yes
thermo 0
''')

    def spec(self,kind,**keys):
        return {'id':'test','kind':kind,'attempts':35,'seed':128,'temperature_K':500,**keys}

    def manifest(self,sites):
        p=Path('sites.json')
        p.write_text(json.dumps({
            'schema':'simsforge.interstitial-sites.v1','bounds':{'lo':[0,0,0],'hi':[12,12,12]},
            'pbc':[True,True,True],'host_atom_count':2,'host_id_max':2,
            'sites':[{'id':f'I{i}','position_A':xyz,'occupancy':None} for i,xyz in enumerate(sites)],
        }))
        return str(p)

    def test_canonical_conserves_species_and_records_all_attempts(self):
        self.lmp.command('set atom 2 type 2')
        spec=self.spec('canonical_swap',swap_types=[1,2])
        summary=run_stage(self.lmp,spec,'swap')
        self.assertEqual(summary['accepted_swaps'],35)
        self.assertEqual(summary['type_populations_initial'],{'1':1,'2':1})
        self.assertEqual(summary['type_populations_initial'],summary['type_populations_final'])
        self.assertEqual(summary['max_position_drift_A'],0)
        with Path('swap/moves.csv').open() as handle:
            rows=list(csv.DictReader(handle))
        self.assertEqual(len(rows),35)
        self.assertEqual(set(r['decision'] for r in rows),{'accepted'})
        self.assertEqual({r['atom_id_1'] for r in rows},{'1','2'})
        with self.assertRaisesRegex(StageError,'already exists'):
            run_stage(self.lmp,spec,'swap')

    def test_site_ids_unchanged_and_catalog_can_recover_occupied_sites(self):
        path=self.manifest([[.25,6,6],[11.75,6,6]])
        spec=self.spec('fixed_site_gcmc',interstitial_type=2,site_manifest=path,mu_eV=0,
                       attempts=45,exclusion_A=1)
        s=run_stage(self.lmp,spec,'moves-1')
        self.assertEqual(s['initial_interstitials'],0)
        self.assertEqual(s['final_catalog_sites'],2)
        self.assertGreater(s['accepted_insertions'],0)
        self.assertGreater(s['accepted_deletions'],0)
        self.assertGreater(s['rejected_hard_conflicts'],0)
        self.assertGreater(s['accepted_reinsertions'],0)
        self.assertEqual(s['occupancy_range'],[0,1])
        t=run_stage(self.lmp,{**spec,'seed':130},'moves-2')
        self.assertEqual(t['initial_interstitials'],s['final_interstitials'])
        with Path('moves-2/site_audit.csv').open() as handle:
            audit=list(csv.DictReader(handle))
        self.assertEqual([(q['site_id'],q['reserved_atom_id']) for q in audit],[('I0','3'),('I1','4')])
        self.assertEqual(sum(int(q['insert_attempts'])+int(q['delete_attempts']) for q in audit),45)

    def test_gcmc_central_scope_rejects_seam_and_keeps_immutable_central_ids(self):
        path=Path(self.manifest([[5,6,7],[6,6.1,8]]))
        spec=self.spec('fixed_site_gcmc',interstitial_type=2,site_manifest=str(path),mu_eV=0,
                       attempts=100,ignore_pbc_gb=True)
        with self.assertRaisesRegex(StageError,'Ignore PBC GB enabled'):
            run_stage(self.lmp,spec,'unscoped')
        m=json.loads(path.read_text())
        m.update(nominal_boundary_y_A=[0,6],nominal_boundary_roles=['periodic-seam','central'],
                 search={'ignore_pbc_gb':True,'excluded_periodic_boundary_indices':[0],
                         'include_grain_interior':False,'half_width_A':2})
        for site in m['sites']:
            site.update(region='grain-boundary',nominal_boundary_index=1)
        m['sites'][0]['position_A'][1]=.1
        path.write_text(json.dumps(m))
        with self.assertRaisesRegex(StageError,'outside the central grain boundary'):
            run_stage(self.lmp,spec,'bad-scope')
        m['sites'][0]['position_A'][1]=6
        path.write_text(json.dumps(m))
        summary=run_stage(self.lmp,spec,'central')
        with Path('central/moves.csv').open() as handle:
            rows=list(csv.DictReader(handle))
        self.assertEqual({r['site_id'] for r in rows},{'I0','I1'})
        self.assertEqual({r['proposal'] for r in rows},{'insert','delete'})
        self.assertTrue(summary['ignore_pbc_gb'])
        self.assertEqual(summary['initial_catalog_sites'],summary['final_catalog_sites'])

    def test_hybrid_interleaves_disjoint_kernels_and_preserves_spectators(self):
        # Ni, Al substitutional pool; a third host type stays fixed, B is empty.
        data=Path('hybrid.data')
        data.write_text("""Hybrid LAMMPS fixture

3 atoms
4 atom types

0 12 xlo xhi
0 12 ylo yhi
0 12 zlo zhi

Masses

1 58.69
2 26.98
3 10.81
4 52.00

Atoms # atomic

1 1 3 3 3
2 2 9 9 9
3 4 1 1 1
""")
        self.lmp.commands_string(f"""clear
units metal
atom_style atomic
boundary p p p
read_data {data}
pair_style zero 4.0
pair_coeff * *
thermo 0
""")
        path=Path(self.manifest([[5,6,7],[6.5,6,7]]))
        m=json.loads(path.read_text())
        m.update(host_atom_count=3,host_id_max=3,host_reference=[[1,3,3,3],[2,9,9,9],[3,1,1,1]])
        path.write_text(json.dumps(m))
        spec=self.spec('hybrid_sgc_gcmc',active_types=[1,2],reference_type=1,
                       delta_mu_eV={'1':0.,'2':0.02},interstitial_type=3,mu_eV=-0.02,
                       site_manifest=str(path),attempts=200,gc_move_fraction=.4,
                       element_by_type={'1':'Ni','2':'Al','3':'B'})
        with self.assertRaisesRegex(StageError,'interstitial type cannot be active'):
            run_stage(self.lmp,{**spec,'active_types':[1,3],'delta_mu_eV':{'1':0.,'3':0.}},'bad-pool')
        with self.assertRaisesRegex(StageError,'chemically distinct'):
            run_stage(self.lmp,{**spec,'element_by_type':{'1':'Ni','2':'Al','3':'Al'}},'bad-chemistry')
        m['host_reference'][0][2]=3.5
        path.write_text(json.dumps(m))
        with self.assertRaisesRegex(StageError,'host positions do not match'):
            run_stage(self.lmp,spec,'wrong-host')
        m['host_reference'][0][2]=3
        path.write_text(json.dumps(m))
        summary=run_stage(self.lmp,spec,'hybrid')
        with Path('hybrid/moves.csv').open() as handle:
            rows=list(csv.DictReader(handle))
        self.assertEqual([int(r['attempt']) for r in rows],list(range(1,201)))
        sgc=[r for r in rows if r['move_family']=='sgc']
        gc=[r for r in rows if r['move_family']=='gcmc']
        self.assertEqual((len(sgc),len(gc)),(summary['sgc_attempts'],summary['gcmc_attempts']))
        self.assertGreater(sum(a['move_family']!=b['move_family'] for a,b in zip(rows,rows[1:])),10)
        self.assertEqual({r['atom_id'] for r in sgc},{'1','2'})
        self.assertEqual({r[k] for r in sgc for k in ('old_type','proposed_type')},{'1','2'})
        self.assertEqual({r['atom_id'] for r in gc},{'4','5'})
        self.assertTrue(all(r['site_id'] for r in gc))
        self.assertEqual({r['proposal'] for r in gc},{'insert','delete'})
        self.assertEqual({r['decision'] for r in gc},{'accepted','rejected'})
        self.assertEqual({r['decision'] for r in sgc},{'accepted','rejected'})
        self.assertTrue(all(q['N_after']==r['N_before'] for q,r in zip(rows,rows[1:])))
        self.assertGreater(summary['accepted_reinsertions'],0)
        self.assertEqual(summary['initial_catalog_sites'],summary['final_catalog_sites'])
        self.assertEqual(summary['type_populations_final']['4'],1)
        self.assertEqual(summary['type_populations_final']['3'],0)
        n=self.lmp.get_natoms()
        self.assertEqual(n,3+summary['final_interstitials'])
        ids=self.lmp.numpy.extract_atom('id')[:n]
        types=self.lmp.numpy.extract_atom('type')[:n]
        self.assertTrue(all(int(t)==3 for i,t in zip(ids,types) if i>3))
        self.assertEqual(summary['max_position_drift_A'],0)

    def test_metropolis_rejected_deletion_restores_identity_position_and_velocity(self):
        self.assertEqual(self.lmp.create_atoms(1,[3],[2],[5,6,7],v=[.1,.2,.3]),1)
        path=self.manifest([[5,6,7]])
        spec=self.spec('fixed_site_gcmc',interstitial_type=2,site_manifest=path,mu_eV=1.5)
        s=run_stage(self.lmp,spec,'reject')
        self.assertEqual(s['initial_interstitials'],1)
        self.assertEqual(s['final_occupancy'],[{'site_id':'I0','atom_id':3}])
        self.assertEqual(s['accepted_deletions'],0)
        ids=self.lmp.numpy.extract_atom('id')
        j=np.flatnonzero(ids==3)[0]
        np.testing.assert_allclose(self.lmp.numpy.extract_atom('v')[j,:3],[.1,.2,.3])
        np.testing.assert_allclose(self.lmp.numpy.extract_atom('x')[j,:3],[5,6,7])
        self.assertEqual(s['max_rollback_error_eV'],0)

    def test_sgc_public_stage_transmutes_only_active_atoms(self):
        self.lmp.command('set atom 2 type 2')
        self.lmp.command('create_atoms 1 single 6 6 6 units box')
        spec=self.spec('sgc_transmute',active_types=[2,1],reference_type=2,
                       delta_mu_eV={'1':-.04,'2':0},attempts=65,
                       element_by_type={'1':'Al','2':'Ni'})
        s=run_stage(self.lmp,spec,'sgc')
        self.assertEqual(s['element_by_type'], {'1':'Al','2':'Ni'})
        self.assertEqual(json.loads(Path('sgc/summary.json').read_text())['element_by_type'], s['element_by_type'])
        self.assertEqual(s['active_atom_count'],3)
        self.assertEqual(s['atom_count'],sum(s['type_populations_final'].values()))
        self.assertEqual(s['accepted_transmutations']+s['rejected_transmutations'],65)
        self.assertGreater(s['accepted_transmutations'],0)
        self.assertGreater(s['rejected_transmutations'],0)
        self.assertEqual(s['max_position_drift_A'],0)

    def test_incompatible_manifest_records_failure_not_success(self):
        path=self.manifest([[5,6,7]])
        m=json.loads(Path(path).read_text())
        m['bounds']['hi'][1]+=1
        Path(path).write_text(json.dumps(m))
        spec=self.spec('fixed_site_gcmc',interstitial_type=2,site_manifest=path,mu_eV=1)
        with self.assertRaisesRegex(StageError,'bounds differ'):
            run_stage(self.lmp,spec,'bad')
        self.assertFalse(Path('bad/summary.json').exists())
        self.assertFalse(json.loads(Path('bad/error.json').read_text())['continue_in_same_instance'])
        self.assertEqual(self.lmp.get_natoms(),2)


if __name__=='__main__':
    unittest.main()

class CanonicalGCUnitTests(unittest.TestCase):
    def test_canonical_kernel_preserves_host_counts_with_occupied_gc_site(self):
        from mc.engine import Canonical
        import random
        state=IdealLattice()
        state.ids=np.array([1,4,5]);state.types=np.array([4,9,2]);state.positions=np.array([[0.,1.,2.],[3.,4.,5.],[6.,7.,8.]])
        def swap(a,b):
            i,j=[int(np.where(state.ids==x)[0][0]) for x in (a,b)]
            state.types[i],state.types[j]=state.types[j],state.types[i]
        state.swap=swap
        class Sites:
            host_ids=state.ids[:2].copy();host_types=state.types[:2].copy();host_xyz=state.positions[:2].copy();occupied={0}
            def audit(self,occupied,host_types=None):
                np.testing.assert_array_equal(state.types[:2],host_types)
                assert state.types[2]==2 and occupied=={0}
        sites=Sites();kernel=Canonical(state,{'swap_types':[4,9]},fixed_sites=sites)
        rng=random.Random(1)
        for i in range(20):
            kernel.trial(i+1,0.,-1.,rng,900.)
            np.testing.assert_array_equal(sites.host_types,state.types[:2])
            assert sorted(state.types[:2])==[4,9]
        self.assertEqual(kernel.accepted,20)
