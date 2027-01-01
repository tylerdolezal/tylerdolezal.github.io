import json
from pathlib import Path
import tempfile
import unittest

from mc.replica_runner import STUDY_SCHEMA, STATUS_SCHEMA, initial_status, main

STUDY = {'schema': STUDY_SCHEMA, 'exportId': 'native-replica-test',
         'replicas': [{'id': 'R01', 'seed': 5}, {'id': 'R02', 'seed': 104734},
                      {'id': 'R03', 'seed': 6}]}
PLAN = {'schema': 'simsforge.mc-plan.v1',
        'stages': [{'id': '001', 'kind': 'lammps_input', 'file': 'sims_file/001_minimize.in'},
                   {'id': '002', 'kind': 'canonical_swap', 'seed': 17},
                   {'id': '003', 'kind': 'sgc_transmute', 'seed': 17}]}


class ReplicaTests(unittest.TestCase):
    def test_seed_vectors_are_repeatable_and_globally_distinct(self):
        state = initial_status(STUDY, PLAN)
        self.assertEqual(state, initial_status(STUDY, PLAN))
        self.assertEqual(state['schema'], STATUS_SCHEMA)
        rows = state['replicas']
        seeds = [n for r in rows for n in r['stageSeeds'].values()]
        self.assertEqual(len(set(seeds)), 6)
        self.assertEqual([r['seed'] for r in rows], [r['stageSeeds']['002'] for r in rows])

    def test_md_seed_is_distinct_and_duplicate_replica_seeds_are_rejected(self):
        rows=initial_status(STUDY, {**PLAN, 'stages': [*PLAN['stages'],
            {'id': '004', 'kind': 'lammps_input', 'file': 'sims_file/004_langevin.in'}]})['replicas']
        native=[n for r in rows for n in r['nativeSeeds'].values()]
        self.assertEqual(len(native),len(set(native)))
        self.assertTrue(all(0<n<900000001 for n in native))
        with self.assertRaisesRegex(RuntimeError, 'distinct'):
            initial_status({**STUDY, 'replicas': [{'id':'R01','seed': 9},{'id': 'R02','seed': 9}]}, PLAN)

    def test_isolated_process_failures_and_results(self):
        fixture_runner = """import json
from pathlib import Path
def cli():
    config = json.loads(Path('configuration/research-study.json').read_text())
    assert config['exportId'] == 'native-replica-test'
    host = Path('configuration/structure.data')
    assert host.read_text() == 'ORIGINAL'
    host.write_text('TEMP-MUTATION')
    plan = json.loads(Path('sims_file/mc_plan.json').read_text())
    seed = plan['stages'][1]['seed']
    Path('results/actual-seed.txt').write_text(str(seed))
    if seed == 104734:
        raise RuntimeError('expected test failure')
    Path('results/mc_run.json').write_text('{"status":"complete"}')
    return 0
"""
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for p in ('configuration','potentials','sims_file','mc'):
                (root / p).mkdir()
            (root / 'config.json').write_text(json.dumps({'job': {'environment':'local','nodes':1,'mpi_processes_per_node':1}}))
            (root / 'sims_file/001_minimize.in').write_text('# Deterministic minimization fixture\n')
            (root / 'configuration/research-study.json').write_text(json.dumps(STUDY))
            (root / 'configuration/structure.data').write_text('ORIGINAL')
            (root / 'sims_file/mc_plan.json').write_text(json.dumps(PLAN))
            (root / 'mc/execute_plan.py').write_text(fixture_runner)
            self.assertEqual(main(root), 1)
            state = json.loads((root / 'results/replica-status.json').read_text())
            rows = state['replicas']
            self.assertEqual([r['status'] for r in rows], ['complete','failed','complete'])
            self.assertEqual([r['returnCode'] for r in rows], [0, 1, 0])
            for row in rows:
                dest = root / 'results' / row['directory']
                self.assertEqual(int((dest / 'actual-seed.txt').read_text()), row['seed'])
            self.assertIn('expected test failure',
                          (root / 'results/replicas/R02/driver.log').read_text())
            self.assertEqual((root / 'configuration/structure.data').read_text(), 'ORIGINAL')
            self.assertEqual(json.loads((root / 'sims_file/mc_plan.json').read_text()), PLAN)
            self.assertFalse(list(root.glob('.simsforge-replica-*')))
            with self.assertRaisesRegex(RuntimeError, 'already exist'):
                main(root)


if __name__ == '__main__':
    unittest.main()
