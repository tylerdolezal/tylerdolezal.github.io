"""Lossless MC retention and block-level observables; no change to the sampler."""
import csv
import gzip
import os
from pathlib import Path
import shutil


def compress_completed_log(path):
    """Atomically compress a closed log. Never remove the source on failure."""
    path = Path(path)
    if not path.is_file():
        return None
    target = path.with_name(path.name + '.gz')
    temp = target.with_name(target.name + '.tmp')
    if target.exists():
        raise FileExistsError(target)
    try:
        with path.open('rb') as src, gzip.open(temp, 'xb', compresslevel=1) as dst:
            shutil.copyfileobj(src, dst, length=1024*1024)
        os.replace(temp, target)
    except BaseException:
        temp.unlink(missing_ok=True)
        raise
    path.unlink()
    return target


class BlockObservables:
    """Exactly weighted post-attempt state averages (including rejected moves).

    Population updates use the published move record, not an additional
    calculation or random draw. Composition is the whole-cell population.
    """
    def __init__(self, file, header, counts, interstitial, interval):
        self.w = csv.writer(file)
        self.ix = {v: i for i, v in enumerate(header)}
        self.counts = {int(k): int(v) for k,v in counts.items()}
        self.types = sorted(self.counts)
        self.interstitial = interstitial
        self.interval = interval
        self.w.writerow(['first_attempt','last_attempt','samples','mean_state_E_eV',
                         'final_state_E_eV','accepted','rejected','other'] +
                        [f'mean_type_{t}_count' for t in self.types] +
                        [f'final_type_{t}_count' for t in self.types])
        self.start = 1
        self.last = 0
        self.reset()

    def reset(self):
        self.energy_sum = 0.
        self.final_energy = None
        self.decisions = [0,0,0]
        self.pop_sum = dict.fromkeys(self.types,0)
        self.pop_since = dict.fromkeys(self.types,self.start)

    def record(self, row):
        def get(key, default=None):
            return row[self.ix[key]] if key in self.ix else default
        attempt = int(get('attempt'))
        if attempt != self.last+1:
            raise ValueError('Nonconsecutive observable attempt')
        decision = get('decision')
        self.decisions[0 if decision=='accepted' else 1 if decision=='rejected' else 2] += 1
        if decision == 'accepted':
            family = get('move_family')
            if family=='sgc' or (family is None and 'old_type' in self.ix):
                self.change(int(get('old_type')), -1, attempt)
                self.change(int(get('proposed_type')), 1, attempt)
            elif family=='gcmc' or (family is None and 'N_after' in self.ix):
                self.change(int(self.interstitial), int(get('N_after'))-int(get('N_before')), attempt)
        self.final_energy = float(get('state_E_eV'))
        self.energy_sum += self.final_energy
        self.last = attempt
        if attempt-self.start+1 == self.interval:
            self.flush()

    def change(self, t, delta, attempt):
        self.pop_sum[t] += self.counts[t]*(attempt-self.pop_since[t])
        self.pop_since[t] = attempt
        self.counts[t] += delta

    def flush(self):
        n = self.last-self.start+1
        if n <= 0:
            return
        mean = [(self.pop_sum[t]+self.counts[t]*(self.last+1-self.pop_since[t]))/n
                for t in self.types]
        self.w.writerow([self.start,self.last,n,self.energy_sum/n,self.final_energy,
                         *self.decisions,*mean,*[self.counts[t] for t in self.types]])
        self.start = self.last+1
        self.reset()


def merge_log_parts(parts, target):
    """Gzip members concatenate losslessly. Leave all source parts on failure."""
    parts = list(parts)
    target = Path(target)
    temp = target.with_name(target.name+'.tmp')
    if target.exists() or temp.exists():
        raise FileExistsError(target)
    try:
        with temp.open('xb') as out:
            for part in parts:
                with Path(part).open('rb') as src:
                    shutil.copyfileobj(src,out,length=1024*1024)
        os.replace(temp,target)
    except BaseException:
        temp.unlink(missing_ok=True)
        raise
    for part in parts:
        Path(part).unlink()


class MCLog:
    """Bound native diagnostic file size without altering LAMMPS calculations.

    All ranks execute log commands; only rank zero manipulates the closed files.
    Complete parts remain valid gzip files if the job aborts before final merge.
    """
    def __init__(self,lmp,path,comm,rank,report):
        self.lmp,self.path,self.comm,self.rank,self.report=lmp,Path(path),comm,rank,report
        self.parts=[]
        self.failed=False

    def rotate(self,attempt=None,final=False):
        self.lmp.command('log none')
        if self.rank==0 and not self.failed:
            try:
                if self.path.is_file():
                    part=self.path.with_name(self.path.stem+'.part'+str(len(self.parts)+1).zfill(6)+'.log')
                    if part.exists() or part.with_name(part.name+'.gz').exists():
                        raise FileExistsError(part)
                    self.path.rename(part)
                    compressed=compress_completed_log(part)
                    if compressed is not None:self.parts.append(compressed)
                if final and self.parts:
                    merge_log_parts(self.parts,self.path.with_name(self.path.name+'.gz'))
            except OSError as exc:
                self.failed=True
                self.report('MC diagnostic compression failed; original diagnostic parts retained: '+str(exc))
        if self.comm is not None:self.comm.Barrier()
        if not final:self.lmp.command('log '+str(self.path)+' append')
