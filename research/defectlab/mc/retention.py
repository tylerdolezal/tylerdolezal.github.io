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
    def __init__(self, file, header, counts, interstitial, interval, potentials=None):
        self.w = csv.writer(file)
        self.ix = {v: i for i, v in enumerate(header)}
        self.counts = {int(k): int(v) for k,v in counts.items()}
        self.types = sorted(self.counts)
        self.interstitial = interstitial
        self.interval = interval
        self.potentials = {int(k): float(v) for k,v in (potentials or {}).items()}
        self.w.writerow(['first_attempt','last_attempt','samples','mean_state_E_eV',
                         'final_state_E_eV','accepted','rejected','other','mean_ensemble_potential_eV','final_ensemble_potential_eV'] +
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
        mean_chem = sum(self.potentials.get(t,0.)*v for t,v in zip(self.types,mean))
        final_chem = sum(self.potentials.get(t,0.)*self.counts[t] for t in self.types)
        self.w.writerow([self.start,self.last,n,self.energy_sum/n,self.final_energy,
                         *self.decisions,self.energy_sum/n-mean_chem,self.final_energy-final_chem,
                         *mean,*[self.counts[t] for t in self.types]])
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


class ScientificHistory:
    """Minimal, lossless post-attempt history, not a full proposal audit.

    Rejected/unavailable attempts repeat the previous accepted-state energy.
    Store it only on acceptance. Directed SGC transitions and GC site
    proposals are retained for composition/occupancy and acceptance analysis.
    """
    def __init__(self, file, header):
        self.w = csv.writer(file)
        self.ix = {v: i for i, v in enumerate(header)}
        order = ('attempt', 'decision', 'state_E_eV', 'move_family',
                 'site_move_family', 'old_type', 'proposed_type', 'proposal', 'site_id')
        self.columns = [k for k in order if k in self.ix]
        self.w.writerow(self.columns)

    def record(self, row):
        values = [row[self.ix[k]] for k in self.columns]
        if row[self.ix['decision']] != 'accepted':
            values[self.columns.index('state_E_eV')] = ''
        self.w.writerow(values)


class ScientificDiagnostics:
    """Keep native warning/error messages without a persistent raw transcript.

    POSIX uses a FIFO drained by a local thread (no MPI or LAMMPS calls from
    the thread). On platforms without FIFOs, filter bounded temporary log
    blocks instead. The primary simulation thread owns all collective calls.
    """
    def __init__(self, lmp, path, comm, rank, report):
        self.lmp, self.path, self.comm, self.rank, self.report = lmp, Path(path), comm, rank, report
        self.raw = self.path.with_name('.' + self.path.name + '.transient')
        self.seen = {}
        self.omitted = 0
        self.sink = None
        self.thread = None
        self.fd = None
        self.stop = None
        self.failure = None
        self.streaming = hasattr(os, 'mkfifo')
        self.local = None
        if rank == 0:
            self.sink = self.path.open('x', encoding='utf-8')
            self.sink.write('Scientific output: only native WARNING/ERROR lines are retained.\n')
            self.sink.flush()
            if self.streaming:
                import tempfile
                import threading
                try:
                    self.local = tempfile.TemporaryDirectory(prefix='simsforge-mc-')
                    fifo = Path(self.local.name)/'diagnostics.fifo'
                    os.mkfifo(fifo, 0o600)
                    self.fd = os.open(fifo, os.O_RDWR | os.O_NONBLOCK)
                    self.raw = fifo
                    self.stop = threading.Event()
                    self.thread = threading.Thread(target=self._drain, daemon=True)
                    self.thread.start()
                except OSError as exc:
                    self.streaming = False
                    if self.fd is not None: os.close(self.fd)
                    self.fd = None
                    if self.local is not None: self.local.cleanup()
                    self.raw = self.path.with_name('.' + self.path.name + '.transient')
                    self.report('Native diagnostic streaming unavailable; filtering bounded temporary blocks: '+str(exc))
        if comm is not None:
            self.streaming, raw = comm.bcast((self.streaming,str(self.raw)) if rank==0 else None,root=0)
            self.raw = Path(raw)
        self.lmp.command('log '+str(self.raw))
        # LAMMPS has opened the FIFO on rank zero; unlink the name, not the live stream.
        if self.streaming and rank == 0:
            self.raw.unlink()
        if comm is not None: comm.Barrier()

    def _message(self, line):
        line = line.strip()
        if not line.startswith(('WARNING', 'ERROR')):
            return
        line = line[:4096]
        if line in self.seen:
            self.seen[line] += 1
        elif len(self.seen) < 100:
            self.seen[line] = 1
            self.sink.write(line+'\n')
            self.sink.flush()
        else:
            self.omitted += 1

    def _drain(self):
        import select
        pending = b''
        try:
            while True:
                readable, _, _ = select.select([self.fd], [], [], .1)
                if not readable:
                    if self.stop.is_set(): break
                    continue
                try: chunk = os.read(self.fd, 65536)
                except BlockingIOError:
                    if self.stop.is_set(): break
                    continue
                if not chunk:
                    if self.stop.is_set(): break
                    continue
                lines = (pending+chunk).split(b'\n')
                pending = lines.pop()
                for line in lines:
                    self._message(line.decode('utf-8', errors='replace'))
            if pending: self._message(pending.decode('utf-8', errors='replace'))
        except BaseException as exc:
            self.failure = str(exc)
            # Continue draining to avoid blocking the native writer.
            while not self.stop.is_set():
                try:
                    if select.select([self.fd], [], [], .1)[0]: os.read(self.fd,65536)
                except BlockingIOError: pass

    def rotate(self, attempt=None, final=False):
        if self.streaming and not final:
            return
        self.lmp.command('log none')
        if self.comm is not None: self.comm.Barrier()
        if self.rank == 0:
            if self.streaming:
                self.stop.set()
                self.thread.join()
                os.close(self.fd)
                if self.local is not None: self.local.cleanup()
            else:
                if self.raw.exists():
                    with self.raw.open(encoding='utf-8',errors='replace') as src:
                        for line in src: self._message(line)
                    self.raw.unlink()
            if final:
                for line,count in self.seen.items():
                    if count>1: self.sink.write(f'Repeated {count} times: {line}\n')
                if self.omitted: self.sink.write(f'Additional distinct diagnostic occurrences omitted: {self.omitted}\n')
                if self.failure: self.sink.write('Diagnostic stream failure: '+self.failure+'\n')
                self.sink.close()
                if self.failure: self.report('MC diagnostic stream failed: '+self.failure)
        if self.comm is not None: self.comm.Barrier()
        if not final: self.lmp.command('log '+str(self.raw))
