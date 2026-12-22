"""Engine-independent stage entry regression: no ASE or LAMMPS required."""
import csv
from pathlib import Path
import tempfile
import unittest
import numpy as np

from mc.engine import AtomicState, run_state_stage


class ReferenceState(AtomicState):
    def __init__(self):
        self.rank, self.size, self.comm, self.ntypes = 0, 1, None, 2
        self.ids = np.array([2, 7, 12, 21])
        self.types = np.array([1, 2, 2, 1])
        self.xyz = np.arange(12, dtype=float).reshape(4, 3)
        self.box = self.read_box()
        self.initialize_audit()

    def read_box(self):
        return np.zeros(3), np.full(3, 20.), np.ones(3, dtype=bool)

    def arrays(self):
        return self.ids.copy(), self.types.copy(), self.xyz.copy()

    def score(self):
        self.dirty_energy = False
        self.score_calls += 1
        return float(np.dot(self.types, [.03, .1, .02, .09]))

    def swap(self, a, b):
        i, j = np.searchsorted(self.ids, [a, b])
        self.types[i], self.types[j] = self.types[j], self.types[i]

    def transmute(self, atom_id, old, new):
        i = np.searchsorted(self.ids, atom_id)
        assert self.types[i] == old
        self.types[i] = new

    def assign_types(self, ids, labels):
        np.testing.assert_array_equal(ids, self.ids)
        self.types[:] = labels

    def version_metadata(self):
        return {'backend': 'reference'}

    def write_snapshot(self, path):
        Path(path).write_text('reference snapshot')


class BackendContract(unittest.TestCase):
    def test_seeded_runs_and_rollback(self):
        for kind, extra in [
            ('canonical_swap', {'swap_types': [1, 2]}),
            ('sgc_transmute', {'active_types': [1, 2], 'reference_type': 1,
                               'delta_mu_eV': {'1': 0., '2': .05}}),
        ]:
            spec = dict(id='001', kind=kind, attempts=100, seed=33,
                        temperature_K=100, validation_mode=True, snapshot_every=25, **extra)
            with tempfile.TemporaryDirectory() as temp:
                a, b = ReferenceState(), ReferenceState()
                ra, rb = (Path(temp)/x for x in ('a', 'b'))
                sa, sb = run_state_stage(a, spec, ra), run_state_stage(b, spec, rb)
                self.assertEqual((ra/'moves.csv').read_bytes(), (rb/'moves.csv').read_bytes())
                self.assertEqual(sa['final_energy_eV'], sb['final_energy_eV'])
                self.assertGreater(sa['rollback_count'], 0)
                self.assertEqual(sa['max_rollback_error_eV'], 0.)
                self.assertEqual(sa['max_position_drift_A'], 0.)
                self.assertEqual(len(list(ra.glob('snapshot_*.dump'))), 4)
                np.testing.assert_array_equal(a.arrays()[0], b.arrays()[0])
                np.testing.assert_array_equal(a.arrays()[1], b.arrays()[1])
                with (ra/'moves.csv').open() as f:
                    self.assertEqual(len(list(csv.DictReader(f))), 100)
