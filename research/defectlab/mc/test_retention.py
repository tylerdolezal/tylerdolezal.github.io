"""Regression checks for lossless retention and exact block statistics."""
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile
import numpy as np
from mc.engine import run_stage
from mc.retention import BlockObservables, compress_completed_log, MCLog
from mc.analysis_archive import pack


class FakeLAMMPS:
    """Small deterministic energy model through the existing LAMMPS state API."""
    def __init__(self):
        self.ids=np.arange(1,9,dtype=int)
        self.types=np.array([1,2,1,2,1,2,1,2],dtype=int)
        self.coords=np.arange(24,dtype=float).reshape(8,3)/10
        self.numpy=self
        self.e=0.
        self.commands=[]
    def extract_setting(self,k): return {'world_size':1,'dimension':3,'molecule_flag':0,'ntypes':2}[k]
    def extract_global(self,k): return {'units':'metal','nlocal':len(self.ids)}[k]
    def extract_box(self): return np.zeros(3),np.ones(3)*10,0.,0.,0.,[1,1,1],0
    def extract_atom(self,k):return {'id':self.ids,'type':self.types,'x':self.coords}[k]
    def get_natoms(self):return len(self.ids)
    def command(self,c):
        self.commands.append(c)
        if c=='run 0 post no':
            self.e=float(np.dot(self.types,np.linspace(-.2,.3,len(self.ids))))
    def extract_compute(self,*args):return self.e
    def version(self):return 20230802


class RetentionTests(unittest.TestCase):
    def test_seeded_exact_history_and_averages(self):
        for kind, extra in [('canonical_swap',{'swap_types':[1,2]}),
            ('sgc_transmute',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03}}),
            ('hybrid_c_sgc',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03},'swap_types':[1,2],'swap_move_fraction':.25})]:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as temp:
                p=Path(temp);a,b=FakeLAMMPS(),FakeLAMMPS()
                spec={'id':'001','kind':kind,'seed':47,'attempts':513,'temperature_K':500.,**extra}
                x=run_stage(a,spec,p/'plain')
                y=run_stage(b,{**spec,'trace_format':'gzip','observables_every':100},p/'compact')
                trace=(p/'plain/moves.csv').read_bytes()
                self.assertEqual(trace,gzip.decompress((p/'compact/moves.csv.gz').read_bytes()))
                for k in x:
                    if k not in ('wall_seconds','attempts_per_second','energy_evaluation_seconds','move_trace','observables_every'):
                        self.assertEqual(x[k],y[k],k)
                self.assertEqual(a.commands,b.commands)
                np.testing.assert_array_equal(a.types,b.types)
                rows=list(csv.DictReader(io.StringIO(trace.decode())))
                blocks=list(csv.DictReader(io.StringIO((p/'compact/observables.csv').read_text())))
                self.assertEqual([int(r['samples']) for r in blocks],[100]*5+[13])
                pop={1:4,2:4}
                for block in blocks:
                    lo,hi=int(block['first_attempt']),int(block['last_attempt'])
                    sub=rows[lo-1:hi]; sums={1:0,2:0}
                    for r in sub:
                        if r['decision']=='accepted' and (kind=='sgc_transmute' or r.get('move_family')=='sgc'):
                            pop[int(r['old_type'])]-=1
                            pop[int(r['proposed_type'])]+=1
                        for t in sums:sums[t]+=pop[t]
                    for t in pop:
                        self.assertAlmostEqual(float(block[f'mean_type_{t}_count']),sums[t]/len(sub))
                        self.assertEqual(int(block[f'final_type_{t}_count']),pop[t])
                    self.assertAlmostEqual(float(block['mean_state_E_eV']),sum(float(r['state_E_eV']) for r in sub)/len(sub))
                    self.assertEqual(int(block['accepted']),sum(r['decision']=='accepted' for r in sub))
                for f in ('species_audit.csv','transition_audit.csv'):
                    if (p/'plain'/f).exists():self.assertEqual((p/'plain'/f).read_bytes(),(p/'compact'/f).read_bytes())

    def test_gc_observables(self):
        f=io.StringIO()
        obs=BlockObservables(f,['attempt','move_family','decision','N_before','N_after','old_type','proposed_type','state_E_eV'],{1:4,2:4,3:0},3,3)
        for r in [[1,'gcmc','accepted',0,1,'','',-3.],[2,'gcmc','rejected',1,1,'','',-3.],[3,'sgc','accepted',1,1,1,2,-4.],[4,'gcmc','accepted',1,0,'','',-2.]]:
            obs.record(r)
        obs.flush()
        a,b=list(csv.DictReader(io.StringIO(f.getvalue())))
        self.assertEqual(float(a['mean_type_3_count']),1)
        self.assertAlmostEqual(float(a['mean_type_1_count']),11/3)
        self.assertEqual(int(b['final_type_3_count']),0)

    def test_rotated_diagnostics_exact_and_failed_parts_preserved(self):
        class LogEngine:
            def __init__(self,path):self.file=path.open('wb')
            def command(self,command):
                if command=='log none':
                    self.file.close()
                else:
                    self.file=Path(command.split()[1]).open('ab')
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'mc_engine_001.log'
            engine=LogEngine(path)
            messages=[]
            log=MCLog(engine,path,None,0,messages.append)
            a=b'trial 1\nWARNING: first warning\n';b=b'trial 2\nERROR: second warning\n'
            engine.file.write(a);log.rotate(10000)
            self.assertTrue((Path(tmp)/'mc_engine_001.part000001.log.gz').is_file())
            engine.file.write(b);log.rotate(final=True)
            self.assertEqual(gzip.decompress(path.with_name(path.name+'.gz').read_bytes()),a+b)
            self.assertEqual(list(Path(tmp).glob('*.part*')),[])
            self.assertEqual(messages,[])
            self.assertFalse(path.exists())
    def test_diagnostics_and_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);r=p/'results';r.mkdir()
            log=r/'mc_engine_001.log';contents=b'run 0 post no\nWARNING: test warning\n'*5000;log.write_bytes(contents)
            compressed=compress_completed_log(log)
            self.assertFalse(log.exists());self.assertEqual(gzip.decompress(compressed.read_bytes()),contents)
            (r/'moves.csv.gz').write_bytes(gzip.compress(b'attempt,decision\n1,accepted\n'))
            for n in ('execution.log','001_nvt.log','end.data','end.restart','snapshot_000001.dump','summary.json','python_error.log'):
                (r/n).write_text(n)
            before={f.name for f in r.iterdir()}
            count,omitted=pack(r,p/'analysis.zip')
            with zipfile.ZipFile(p/'analysis.zip') as z:
                self.assertIsNone(z.testzip())
                names=z.namelist()
                self.assertIn('results/moves.csv.gz',names);self.assertIn('results/001_nvt.log',names);self.assertIn('results/python_error.log',names)
                self.assertNotIn('results/execution.log',names);self.assertNotIn('results/mc_engine_001.log.gz',names)
                self.assertEqual(len(json.loads(z.read('results/analysis-archive.json'))['omitted']),2)
            self.assertEqual(before,{f.name for f in r.iterdir()})
