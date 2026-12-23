"""Scientific output must preserve state and exact statistics without full traces."""
import csv
import gzip
import io
import json
import tempfile
import unittest
from pathlib import Path
from mc.engine import run_stage
from mc.retention import ScientificDiagnostics, ScientificHistory
from mc.test_retention import FakeLAMMPS


class ScientificTests(unittest.TestCase):
    def test_seed_parity(self):
        for kind, extra in [
            ('canonical_swap',{'swap_types':[1,2]}),
            ('sgc_transmute',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03}}),
            ('hybrid_c_sgc',{'active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0.,'2':-.03},'swap_types':[1,2],'swap_move_fraction':.25})]:
            with self.subTest(kind=kind),tempfile.TemporaryDirectory() as tmp:
                path=Path(tmp)
                spec={'id':'001','kind':kind,'seed':47,'attempts':513,'temperature_K':500.,'observables_every':17,**extra}
                old=run_stage(FakeLAMMPS(),spec,path/'full')
                new=run_stage(FakeLAMMPS(),{**spec,'trace_format':'scientific'},path/'scientific')
                for key in old:
                    if key not in ('wall_seconds','attempts_per_second','energy_evaluation_seconds','move_trace'):
                        self.assertEqual(old[key],new[key],key)
                self.assertEqual(new['history_schema'],'simsforge.mc-state-history.v1')
                self.assertFalse((path/'scientific/moves.csv').exists())
                self.assertFalse((path/'scientific/moves.csv.gz').exists())
                self.assertEqual(list((path/'scientific').glob('snapshot*')),[])
                with gzip.open(path/'scientific/history.csv.gz','rt') as f:
                    reader=csv.DictReader(f);rows=list(reader)
                    self.assertNotIn('log_alpha',reader.fieldnames)
                    self.assertNotIn('ln_u',reader.fieldnames)
                    self.assertNotIn('atom_id',reader.fieldnames)
                full=list(csv.DictReader((path/'full/moves.csv').read_text().splitlines()))
                self.assertEqual(len(rows),len(full))
                energy=old['initial_energy_eV']
                for row,other in zip(rows,full):
                    if row['decision']=='accepted':energy=float(row['state_E_eV'])
                    else:self.assertEqual(row['state_E_eV'],'')
                    self.assertEqual(energy,float(other['state_E_eV']))
                    for f in row:
                        if f!='state_E_eV':self.assertEqual(row[f],other[f])
                for file in ('observables.csv','species_audit.csv','transition_audit.csv'):
                    if (path/'full'/file).exists():
                        self.assertEqual((path/'full'/file).read_bytes(),(path/'scientific'/file).read_bytes())

    def test_fifo_native_warning_filter(self):
        class Mimic:
            # Mimics LAMMPS opening and closing its log; a real native
            # assessment is performed separately when the wrapper is installed.
            def __init__(self): self.file=None
            def command(self,c):
                if self.file:self.file.close();self.file=None
                if c!='log none':self.file=open(c[4:],'w')
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'mc_diagnostics_001.log';lmp=Mimic()
            diag=ScientificDiagnostics(lmp,path,None,0,print)
            lmp.file.write('run 0 post no\n'+('WARNING: test message\n'*3))
            for i in range(15000):lmp.file.write('ordinary output not retained\n')
            diag.rotate(10000)
            lmp.file.write('ERROR: something happened\n')
            diag.rotate(final=True)
            result=path.read_text()
            self.assertIn('WARNING: test message',result)
            self.assertIn('Repeated 3 times',result)
            self.assertIn('ERROR: something happened',result)
            self.assertNotIn('ordinary output',result)
            self.assertEqual(list(Path(tmp).iterdir()),[path])


if __name__=='__main__':unittest.main()
