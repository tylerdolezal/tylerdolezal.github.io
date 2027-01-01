import csv
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import numpy as np
from .csro_pairs import PairTrace
from .engine import FixedSites, run_stage
from .test_csro import fcc
from .test_retention import FakeLAMMPS


class PairTraceTests(unittest.TestCase):
    def read(self, handler, meta, update):
        with TemporaryDirectory() as temp:
            t=PairTrace(handler,{'csro_geometry':meta},Path(temp),2,5)
            with ExitStack() as stack:
                t.attach(stack)
                t.sample(0)
                update()
                for a in range(1,6): t.sample(a)
            result=t.finish()
            with t.path.open() as f: rows=list(csv.DictReader(f))
            self.assertEqual(len(rows),result['rows'])
            return rows

    def test_ordered_fcc_and_dynamic_reference(self):
        h=SimpleNamespace(coords=fcc(3),labels=np.tile([2,1,1,1],27),types=[1,2],
            state=SimpleNamespace(box=(np.zeros(3),np.full(3,3.),np.ones(3,dtype=bool))))
        def update(): h.labels[:]=1
        rows=self.read(h,{'parent':'FCC','lattice_parameter':1.,'geometry':'bulk'},update)
        initial=next(r for r in rows if r['attempt']=='0' and r['central_type']=='2')
        self.assertAlmostEqual(float(initial['alpha']),-1/3)
        self.assertEqual(int(initial['neighbor_bonds']),27*12)
        self.assertTrue(all(r['alpha']=='' for r in rows if r['attempt']!='0'))

    def test_gc_catalog_vacancy_reference_and_occupancy_changes(self):
        gc=object.__new__(FixedSites)
        gc.state=SimpleNamespace(box=(np.zeros(3),np.full(3,10.),np.ones(3,dtype=bool)))
        gc.host_types=np.array([1,2])
        gc.host_xyz=np.array([[3.,3.,3.],[5.,3.,3.]])
        gc.xyz=np.array([[4.,3.,3.],[4.,4.,3.],[8.,8.,8.],[8.,9.,8.]])
        gc.atom_type=3
        gc.occupied=set()
        rows=self.read(gc,{'parent':'BCC','lattice_parameter':2.},lambda:gc.occupied.update([0,1]))
        oo=[r for r in rows if r['family']=='interstitial-interstitial']
        self.assertEqual(oo[0]['alpha'],'')
        self.assertEqual((oo[1]['matching_bonds'],oo[1]['reference_count'],oo[1]['reference_population']),('2','2','4'))
        self.assertAlmostEqual(float(oo[1]['alpha']),-1.)
        self.assertEqual([r['attempt'] for r in oo],['0','2','4'])
        self.assertEqual({r['family'] for r in rows},{'host-host','interstitial-host','interstitial-interstitial'})

    def test_recorder_does_not_change_sampling_or_energy_calls(self):
        for kind,extra in [('canonical_swap',{'swap_types':[1,2]}),
            ('sgc_transmute',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03}}),
            ('hybrid_c_sgc',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03},'swap_types':[1,2],'swap_move_fraction':.25})]:
            with TemporaryDirectory() as temp:
                p=Path(temp); a,b=FakeLAMMPS(),FakeLAMMPS()
                spec={'id':'001','kind':kind,'seed':47,'attempts':50,'temperature_K':500.,'observables_every':5,**extra}
                run_stage(a,spec,p/'plain')
                summary=run_stage(b,{**spec,'csro_geometry':{'parent':'FCC','lattice_parameter':1.}},p/'recorded')
                self.assertEqual(a.commands,b.commands)
                self.assertEqual((p/'plain/moves.csv').read_bytes(),(p/'recorded/moves.csv').read_bytes())
                self.assertEqual(summary['csro_recording']['rows'],22)
                self.assertEqual(summary['csro_recording']['status'],'recorded')

    def test_gc_production_all_static_combinations(self):
        from . import test_gc_mpi_driver as driver
        class Serial:
            def allgather(self,v): return [v]
            def allreduce(self,v): return v
            def bcast(self,v,root=0): return v
            def Barrier(self): pass
            def Get_rank(self): return 0
            def Get_size(self): return 1
        driver.rank,driver.size,driver.comm=0,1,Serial()
        tmp,root=driver.catalog()
        try:
            cfg=driver.spec(root)
            cfg.update(gc_sampling='static',mu_eV=100.,observables_every=5,attempts=20,
                       csro_geometry={'parent':'BCC','lattice_parameter':2.86},trace_format='scientific')
            for kind,extra in [
                ('fixed_site_gcmc',{}),
                ('hybrid_c_gcmc',dict(swap_types=[1,2],gc_move_fraction=.5)),
                ('hybrid_sgc_gcmc',dict(active_types=[1,2],reference_type=1,delta_mu_eV={'1':0.,'2':0.},gc_move_fraction=.5)),
                ('hybrid_c_sgc_gcmc',dict(active_types=[1,2],reference_type=1,delta_mu_eV={'1':0.,'2':0.},gc_move_fraction=.5,swap_types=[1,2],swap_move_fraction=.5))]:
                with self.subTest(kind=kind):
                    a=run_stage(driver.Backend(),{**cfg,**extra,'kind':kind},root/kind,comm=driver.comm)
                    self.assertEqual(a['csro_recording']['status'],'recorded')
                    self.assertEqual(a['csro_recording']['rows'],25)
                    self.assertTrue((root/kind/'csro_pairs.csv').exists())
        finally: tmp.cleanup()
