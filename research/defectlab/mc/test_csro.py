"""Native observer mathematics, shell geometry, and scheduling checks."""
from contextlib import ExitStack
import csv
from itertools import product
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
from .csro import observe, shell_neighbors, Trace


def fcc(r):
    return np.array([np.array(i)+b for i in product(range(r),repeat=3)
                     for b in ((0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0))])


class TestCSRO(unittest.TestCase):
    def test_shell_geometry_and_ordered_l12(self):
        xyz=fcc(3)
        for shell,k in enumerate((12,6,24),1):
            g=shell_neighbors(xyz,np.full(3,3.),'FCC',1.,shell)
            self.assertEqual(g.shape,(108,k))
            for i,j in enumerate(g):
                self.assertNotIn(i,j)
                for a in j: self.assertIn(i,g[a])
        graph=shell_neighbors(xyz,np.full(3,3.),'FCC',1.,1)
        # An L12 minority site sees only the majority in its first shell.
        alpha,n,xb=observe(np.tile([2,1,1,1],27),graph,2,1)
        self.assertAlmostEqual(alpha,-1/3)
        self.assertEqual((n,xb),(27,.75))
        with self.assertRaisesRegex(ValueError,'half the periodic box'):
            shell_neighbors(fcc(2),np.full(3,2.),'FCC',1.,2)

    def test_post_burn_schedule_and_atomic_visibility(self):
        xyz=fcc(2);n=len(xyz);box=(np.zeros(3),np.full(3,2.),np.ones(3))
        h=SimpleNamespace(coords=xyz,ids=np.arange(n),types=[1,2],state=SimpleNamespace(box=box))
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'csro.csv'
            trace=Trace(h,{'pair':[2,1],'parent':'FCC','latticeParameterA':1.,'shell':1,'burnInSweeps':1,
                           'sampleEverySweeps':2,'output':str(path)})
            with ExitStack() as stack:
                trace.attach(stack)
                for a in range(1,7*n+1): trace.sample(a,np.tile([2,1,1,1],8))
                self.assertFalse(path.exists())
            trace.finish()
            with path.open() as handle:
                self.assertEqual([int(row['sweep']) for row in csv.DictReader(handle)],[3,5,7])

    def test_attempt_cadence_fractional_sweep_and_rejected_states(self):
        xyz=fcc(2);n=len(xyz)
        h=SimpleNamespace(coords=xyz,ids=np.arange(n),types=[1,2],
                          state=SimpleNamespace(box=(np.zeros(3),np.full(3,2.),np.ones(3))))
        labels=np.tile([2,1,1,1],8)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'csro.csv'
            trace=Trace(h,{'pair':[2,1],'parent':'FCC','latticeParameterA':1.,'shell':1,
                           'burnInSweeps':0,'sampleEveryAttempts':3,'output':str(path)})
            with ExitStack() as stack:
                trace.attach(stack)
                for a in range(1,10): trace.sample(a,labels)
            trace.finish()
            with path.open() as handle: rows=list(csv.DictReader(handle))
            self.assertEqual([int(row['attempt']) for row in rows],[3,6,9])
            self.assertAlmostEqual(float(rows[0]['sweep']),3/n)
            self.assertEqual(len({row['alpha'] for row in rows}),1)
