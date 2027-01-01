"""Metropolis sampling on an audited atomic state; native LAMMPS adapter retained."""
import csv
import gzip
import time
import tempfile
import os
from contextlib import contextmanager
from contextlib import ExitStack
import hashlib
import itertools
import json
import math
from pathlib import Path
from .retention import BlockObservables, ScientificHistory
import random

import numpy as np

KB_EV_K = 8.617333262145e-5
XYZ_TOL_A = 1e-8
BOX_TOL_A = 1e-8
DELETE_GROUP = '_simsforge_mc_delete'
MAX_SITES = 100000
MAX_NEIGHBOR_CHECKS = 10000000
MAX_CONFLICT_PAIRS = 2000000


class StageError(RuntimeError):
    """An MC state or input could not be verified."""


def require(condition, message):
    if not condition:
        raise StageError(message)


def number(value, name, lo=None):
    require(type(value) in (int, float), f'{name} must be a number')
    try:
        value = float(value)
    except OverflowError as e:
        raise StageError(f'{name} must be finite') from e
    require(math.isfinite(value) and (lo is None or value >= lo), f'Invalid {name}')
    return value


def integer(value, name, lo=1):
    require(type(value) is int and value >= lo, f'{name} must be an integer >= {lo}')
    return value


def _write_json(path, data):
    def convert(value):
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return value.tolist()
        raise TypeError(f'Unsupported JSON value: {type(value).__name__}')
    path = Path(path)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8',
                                         dir=path.parent, prefix='.'+path.name+'.',
                                         delete=False) as handle:
            temporary = Path(handle.name)
            json.dump(data, handle, indent=2, allow_nan=False, default=convert)
            handle.write('\n')
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def log_acceptance(delta_e, delta_n, mu, temperature):
    """Symmetric pair swaps (dn=0) or uniform fixed-site flips (dn=±1)."""
    return min(0.0, -(delta_e - mu * delta_n) / (KB_EV_K * temperature))


def _energy_tol(energy):
    return max(2e-8, 64 * math.ulp(energy))


@contextmanager
def output_file(path, state):
    opener = gzip.open if path.suffix == '.gz' else open
    with ((opener(path, 'xt', newline='', encoding='utf-8', **({'compresslevel':1} if path.suffix=='.gz' else {}))) if state.rank == 0 else open(os.devnull,'w')) as f:
        yield f

class SharedRandom:
    def __init__(self, seed, state):
        self.rng=random.Random(seed); self.state=state
    def draw(self, method, *args):
        value=getattr(self.rng,method)(*args) if self.state.rank==0 else None
        return self.state.comm.bcast(value,root=0) if self.state.comm is not None else value
    def random(self): return self.draw('random')
    def randrange(self,*args): return self.draw('randrange',*args)
    def choice(self,seq): return self.draw('choice',seq)

class AtomicState:
    """Common MC state contract. Concrete adapters own mutations and evaluation.

    Units: whole-cell eV, Cartesian Å, positive 1-based atom type IDs.
    Arrays must be sorted by persistent atom ID. Frozen-coordinate methods
    require an orthogonal, invariant box. Any failed mutation aborts the run.
    """
    def initialize_audit(self):
        self.score_seconds=0.; self.score_calls=0
        self.max_drift = 0.0
        self.audits = 0
        self.max_rollback = 0.0
        self.rollback_interval = 0
        self.validation = False
        self.rollback_count = 0
        self.rollback_energy_audits = 0
        self.dirty_energy = False
        self.relaxation = None
        self.relaxation_calls = 0
        self.max_site_displacement = 0.0

    def assert_box(self):
        lo, hi, periodic = self.read_box()
        base_lo, base_hi, base_periodic = self.box
        require(np.array_equal(periodic, base_periodic) and
                np.max(np.abs(lo - base_lo)) < BOX_TOL_A and np.max(np.abs(hi - base_hi)) < BOX_TOL_A,
                'The box changed during frozen-coordinate MC; shrink-wrap is unsupported if it moves')

    def check_positions(self, found, expected):
        self.assert_box()
        lo, hi, periodic = self.box
        diff = found - expected
        diff[:, periodic] -= (hi - lo)[periodic] * np.rint(diff[:, periodic] / (hi - lo)[periodic])
        drift = float(np.max(np.abs(diff)))
        self.max_drift = max(self.max_drift, drift)
        require(drift < XYZ_TOL_A, f'Frozen positions moved by {drift:.4g} Å')

    def rejected_trial(self, energy):
        # The caller has restored the accepted atomic state.
        self.rollback_count += 1
        self.dirty_energy = True
        if self.rollback_interval and self.rollback_count % self.rollback_interval == 0:
            self.verify_accepted_energy(energy)

    def verify_accepted_energy(self, energy):
        restored = self.score()
        self.check_rollback(restored, energy)
        self.rollback_energy_audits += 1

    def check_rollback(self, restored, energy):
        error = abs(restored - energy)
        self.max_rollback = max(self.max_rollback, error)
        require(error < _energy_tol(energy), f'Rejected trial did not restore the prior energy (difference {error:.6g} eV)')


class LammpsState(AtomicState):
    def __init__(self, lmp, comm=None):
        self.lmp = lmp
        self.size=int(lmp.extract_setting('world_size'))
        self.comm=comm if self.size>1 else None
        require(self.size==1 or self.comm is not None,'MPI communicator unavailable')
        self.rank=self.comm.Get_rank() if self.comm is not None else 0
        units = lmp.extract_global('units')
        if isinstance(units, bytes):
            units = units.decode()
        require(units == 'metal', 'Python MC requires LAMMPS units metal')
        require(lmp.extract_setting('dimension') == 3 and lmp.extract_setting('molecule_flag') == 0,
                'Python MC requires 3D non-molecular atoms')
        self.ntypes = int(lmp.extract_setting('ntypes'))
        require(self.ntypes > 0, 'Initialize LAMMPS atom types before running MC')
        self.box = self.read_box()
        self.initialize_audit()

    def read_box(self):
        lower, upper, xy, yz, xz, periodic, _ = self.lmp.extract_box()
        lower, upper = np.array(lower, dtype=float), np.array(upper, dtype=float)
        require(lower.shape == upper.shape == (3,) and np.isfinite(lower).all() and
                np.isfinite(upper).all() and np.all(upper > lower) and
                all(float(q) == 0 for q in (xy, yz, xz)),
                'Python MC requires a finite orthogonal box')
        return lower, upper, np.asarray(periodic, dtype=bool)

    def arrays(self):
        local = int(self.lmp.extract_global('nlocal'))
        ids = self.lmp.numpy.extract_atom('id')[:local]
        types = self.lmp.numpy.extract_atom('type')[:local]
        xyz = self.lmp.numpy.extract_atom('x')[:local, :3]
        if self.comm is not None:
            chunks=self.comm.allgather((ids.copy(),types.copy(),xyz.copy()))
            ids,types,xyz=(np.concatenate([c[i] for c in chunks],axis=0) for i in range(3))
        require(self.lmp.get_natoms() == len(ids) and len(ids)>0, 'LAMMPS atom count mismatch')
        order = np.argsort(ids)
        ids, types, xyz = ids[order].copy(), types[order].copy(), xyz[order].copy()
        require(np.all(np.diff(ids) > 0) and ids[0] > 0 and np.isfinite(xyz).all() and
                np.all((types >= 1) & (types <= self.ntypes)),
                'LAMMPS atoms must have finite coordinates, unique positive IDs and valid types')
        return ids, types, xyz

    def score(self):
        # Full preamble rebuilds EAM/neighbors/ghosts after replacing types or
        # creating/deleting atoms. thermo_pe is the whole-cell energy in eV
        # regardless of thermo_modify norm or the displayed thermo columns.
        start=time.perf_counter()
        self.lmp.command('run 0 post no')
        pe = float(self.lmp.extract_compute('thermo_pe', 0, 0))
        require(math.isfinite(pe), 'Nonfinite whole-cell potential energy')
        if self.comm is not None: pe=self.comm.bcast(pe if self.rank==0 else None,root=0)
        self.score_seconds+=time.perf_counter()-start; self.score_calls+=1
        self.dirty_energy = False
        return pe

    def swap(self, a, b):
        n = int(self.lmp.extract_global('nlocal'))
        ids = self.lmp.numpy.extract_atom('id')[:n]
        types = self.lmp.numpy.extract_atom('type')[:n]
        match_a, match_b = np.flatnonzero(ids == a), np.flatnonzero(ids == b)
        if self.comm is not None:
            ta,tb=self.comm.allreduce(int(types[match_a[0]]) if len(match_a) else 0),self.comm.allreduce(int(types[match_b[0]]) if len(match_b) else 0)
            require(self.comm.allreduce(len(match_a))==self.comm.allreduce(len(match_b))==1 and ta!=tb,'Invalid distributed swap')
            types[match_a]=tb; types[match_b]=ta
            return
        require(len(match_a) == len(match_b) == 1, 'Could not locate both atoms for a type swap')
        i, j = int(match_a[0]), int(match_b[0])
        require(types[i] != types[j], 'A canonical proposal must swap unlike types')
        types[i], types[j] = int(types[j]), int(types[i])

    def transmute(self, atom_id, old_type, new_type):
        n = int(self.lmp.extract_global('nlocal'))
        ids = self.lmp.numpy.extract_atom('id')[:n]
        types = self.lmp.numpy.extract_atom('type')[:n]
        hit = np.flatnonzero(ids == atom_id)
        if self.comm is not None:
            require(self.comm.allreduce(len(hit))==1 and self.comm.allreduce(int(types[hit[0]]) if len(hit) else 0)==old_type,'Invalid distributed transmutation')
            require(old_type!=new_type and 1<=new_type<=self.ntypes,'Invalid target type')
            types[hit]=new_type
            return
        require(len(hit) == 1 and types[int(hit[0])] == old_type,
                f'Could not find atom {atom_id} with the expected type {old_type}')
        require(old_type != new_type and 1 <= new_type <= self.ntypes, 'Invalid target transmutation type')
        types[int(hit[0])] = new_type

    def read_atom(self, atom_id):
        n = int(self.lmp.extract_global('nlocal'))
        ids = self.lmp.numpy.extract_atom('id')[:n]
        match = np.flatnonzero(ids == atom_id)
        if self.comm is not None:
            owners=self.comm.allgather(self.rank if len(match) else None)
            owners=[r for r in owners if r is not None]
            require(len(owners)==1,'Invalid distributed atom ownership')
            if self.rank!=owners[0]: return self.comm.bcast(None,root=owners[0])
        require(len(match) == 1, f'Could not locate atom {atom_id}')
        j = int(match[0])
        data = {
            'x': self.lmp.numpy.extract_atom('x')[j, :3].tolist(),
            'v': self.lmp.numpy.extract_atom('v')[j, :3].tolist(),
            'image': [int(self.lmp.numpy.extract_atom('image')[j])],
        }
        return self.comm.bcast(data,root=self.rank) if self.comm is not None else data

    def insert(self, atom_id, atom_type, xyz, old=None):
        opts = {'v': old['v'], 'image': old['image']} if old is not None else {}
        coords = old['x'] if old is not None else xyz.tolist()
        made = self.lmp.create_atoms(1, [atom_id], [atom_type], coords, **opts)
        require(made == 1, f'LAMMPS failed to create interstitial atom ID {atom_id}')
        # Verify exactly one owned copy across all MPI domains.
        if self.comm is not None:
            n=int(self.lmp.extract_global('nlocal'))
            ids=self.lmp.numpy.extract_atom('id')[:n]
            require(self.comm.allreduce(int(np.count_nonzero(ids==atom_id)))==1,'Distributed insertion ownership mismatch')

    def delete(self, atom_id):
        require(not self.lmp.has_id('group', DELETE_GROUP), f'LAMMPS group {DELETE_GROUP} is already in use')
        self.lmp.command(f'group {DELETE_GROUP} id {atom_id}')
        try:
            self.lmp.command(f'delete_atoms group {DELETE_GROUP} compress no')
        finally:
            self.lmp.command(f'group {DELETE_GROUP} delete')

    def snapshot(self):
        n=int(self.lmp.extract_global('nlocal'))
        fields=('id','type','x','v','image')
        local={k:self.lmp.numpy.extract_atom(k)[:n].copy() for k in fields}
        if self.comm is not None:
            parts=self.comm.allgather(local)
            local={k:np.concatenate([p[k] for p in parts],axis=0) for k in fields}
        order=np.argsort(local['id'])
        require(len(order)==self.lmp.get_natoms() and len(np.unique(local['id']))==len(order) and
                np.all(local['id']>0) and np.all((local['type']>=1)&(local['type']<=self.ntypes)) and
                np.isfinite(local['x']).all() and np.isfinite(local['v']).all(),
                'Invalid snapshot atom ownership, types or coordinates')
        return {k:local[k][order] for k in fields}

    def restore_snapshot(self, saved, energy):
        self.assert_box()
        if self.comm is not None:
            # Recreate the accepted atomic state collectively to place atoms on
            # their correct domains even if a trial migrated them far away.
            # Only atomic systems without persistent per-atom fixes/groups are
            # eligible; checked at stage entry. Each rank passes the same
            # sorted global snapshot to the collective LAMMPS API.
            self.lmp.command('delete_atoms group all compress no')
            made=self.lmp.create_atoms(len(saved['id']),saved['id'].tolist(),saved['type'].tolist(),
                saved['x'].reshape(-1).tolist(),v=saved['v'].reshape(-1).tolist(),image=saved['image'].tolist())
            require(made==len(saved['id']),'Distributed rollback failed to recreate accepted atoms')
        else:
            current = set(map(int,self.arrays()[0]))
            desired = set(map(int,saved['id']))
            for id_ in current-desired:
                self.delete(id_)
            for j,id_ in enumerate(saved['id']):
                if int(id_) not in current:
                    self.insert(int(id_),int(saved['type'][j]),saved['x'][j],
                                old={'x':saved['x'][j].tolist(),'v':saved['v'][j].tolist(),
                                     'image':[int(saved['image'][j])]})
            n = int(self.lmp.extract_global('nlocal'))
            order = np.argsort(self.lmp.numpy.extract_atom('id')[:n])
            require(np.array_equal(self.lmp.numpy.extract_atom('id')[:n][order],saved['id']),
                    'Relaxed rollback atom IDs differ')
            for k in ('type','x','v','image'):
                self.lmp.numpy.extract_atom(k)[:n][order] = saved[k]
        self.assert_box()
        self.rollback_count += 1
        self.verify_accepted_energy(energy)
        restored = self.snapshot()
        for k in saved:
            require((np.array_equal(restored[k],saved[k]) if k in ('id','type','image') else np.allclose(restored[k],saved[k],atol=XYZ_TOL_A,rtol=0)),
                    f'Relaxed rollback did not restore {k}')


    def assign_types(self, ids, labels):
        local=int(self.lmp.extract_global('nlocal'))
        local_ids=self.lmp.numpy.extract_atom('id')[:local]
        local_types=self.lmp.numpy.extract_atom('type')[:local]
        local_types[:]=labels[np.searchsorted(ids,local_ids)]

    def move_atom(self, atom_id, position):
        self.lmp.command('set atom %d x %.17g y %.17g z %.17g'%(atom_id,*position))

    def write_snapshot(self, path):
        self.lmp.command(f'write_dump all custom {path} id type x y z modify sort id')

    def validate_relaxation(self):
        if self.comm is not None:
            require(callable(getattr(self.lmp,'available_ids',None)), 'MPI relaxation requires LAMMPS group/fix introspection')
            require({g for g in self.lmp.available_ids('group') if g is not None} <= {'all'} and not self.lmp.available_ids('fix'),
                    'MPI relaxation-assisted GC requires no persistent groups or fixes')

    def version_metadata(self):
        return {'lammps_version': self.lmp.version()}



def trial_snapshot(state):
    return state.snapshot() if getattr(state,'relaxation',None) is not None else None


def trial_score(state, saved, energy):
    if saved is None:
        return state.score()
    from .gc_reference import minimize
    try:
        state.relaxation_calls += 1
        return minimize(state,state.relaxation)['energy_eV']
    except Exception:
        state.restore_snapshot(saved,energy)
        raise



class Canonical:
    header = ['attempt','atom_id_1','atom_type_1_before','atom_id_2','atom_type_2_before',
              'decision','delta_E_eV','log_alpha','ln_u','state_E_eV']

    def __init__(self, state, spec, fixed_sites=None):
        self.state = state
        self.fixed_sites = fixed_sites
        types = spec.get('swap_types')
        require(isinstance(types, (list, tuple)) and len(types) == 2,
                'Canonical atom swap requires exactly two type IDs')
        self.types = tuple(integer(t, 'swap type') for t in types)
        require(self.types[0] != self.types[1] and max(self.types) <= state.ntypes,
                'Swap types must be distinct types in the initialized system')
        self.ids, self.labels, self.coords = state.arrays() if fixed_sites is None else (fixed_sites.host_ids, fixed_sites.host_types, fixed_sites.host_xyz)
        require(all(np.any(self.labels == t) for t in self.types), 'Both swap types must already exist')
        self.all_types = np.bincount(self.labels, minlength=state.ntypes + 1)
        self.accepted = self.rejected = 0

    def audit(self, expected):
        state = self.state
        if self.fixed_sites is not None:
            self.fixed_sites.audit(self.fixed_sites.occupied, host_types=expected)
            require(np.array_equal(np.bincount(expected,minlength=state.ntypes+1),self.all_types),'Canonical host populations changed')
            return
        ids, labels, xyz = state.arrays()
        state.audits += 1
        require(np.array_equal(ids, self.ids) and np.array_equal(labels, expected) and
                np.array_equal(np.bincount(labels, minlength=state.ntypes+1), self.all_types),
                'Canonical swap changed the expected atom IDs or type populations')
        state.check_positions(xyz, self.coords)

    def trial(self, attempt, energy, ln_u, rng, temperature):
        state = self.state
        i, j = (int(rng.choice(np.flatnonzero(self.labels == t))) for t in self.types)
        a, b = int(self.ids[i]), int(self.ids[j])
        expected = self.labels.copy()
        expected[i], expected[j] = expected[j], expected[i]
        saved = trial_snapshot(state)
        state.swap(a, b)
        trial_energy = trial_score(state,saved,energy)
        if state.validation: self.audit(expected)
        delta = trial_energy - energy
        alpha = log_acceptance(delta, 0, 0, temperature)
        require(math.isfinite(delta) and not math.isnan(alpha), 'Nonfinite canonical energy difference')
        if ln_u < alpha:
            self.accepted += 1
            self.labels = expected
            if self.fixed_sites is not None:
                self.fixed_sites.host_types = expected
            energy, decision = trial_energy, 'accepted'
        else:
            if saved is not None: state.restore_snapshot(saved,energy)
            else:
                state.swap(a, b)
            if state.validation: self.audit(self.labels)
            if saved is None: state.rejected_trial(energy)
            self.rejected += 1
            decision = 'rejected'
        return energy, [attempt,a,self.types[0],b,self.types[1],decision,delta,alpha,ln_u,energy]

    def finish(self, out):
        self.audit(self.labels)
        populations = {str(i):int(n) for i,n in enumerate(self.all_types) if i}
        return {'atom_count':len(self.ids),'swap_types':list(self.types),'accepted_swaps':self.accepted,'rejected_swaps':self.rejected,
                'type_populations_initial':populations,'type_populations_final':populations}


class SemiGrandCanonical:
    """Unconstrained SGC substitutional transmutations on a fixed site set."""

    header = ['attempt','atom_id','old_type','proposed_type','state_type','decision',
              'delta_E_eV','delta_mu_new_minus_old_eV','log_alpha','ln_u','state_E_eV',
              'old_type_count_after','proposed_type_count_after']
    counters = ('from_attempts','to_attempts','from_accepted','to_accepted')

    def __init__(self, state, spec, fixed_sites=None):
        self.state = state
        self.fixed_sites = fixed_sites
        types = spec.get('active_types')
        require(isinstance(types,(list,tuple)) and len(types)>=2,
                'SGC requires at least two active LAMMPS atom types')
        self.types = tuple(integer(t,'active type') for t in types)
        require(len(set(self.types))==len(self.types) and max(self.types)<=state.ntypes,
                'SGC active types must be distinct types in the initialized LAMMPS system')
        self.type_index = {t:i for i,t in enumerate(self.types)}
        self.reference = integer(spec.get('reference_type'),'reference type')
        require(self.reference in self.type_index,'SGC reference type must be active')
        delta = spec.get('delta_mu_eV')
        require(isinstance(delta,dict) and set(delta)=={str(t) for t in self.types},
                'SGC requires one relative chemical potential for each active type and no other types')
        self.mu = {t:number(delta[str(t)],f'relative chemical potential for type {t}') for t in self.types}
        require(self.mu[self.reference]==0,'SGC reference relative chemical potential must be exactly zero')
        require(math.isfinite(max(self.mu.values())-min(self.mu.values())),
                'SGC chemical potential differences must be finite')
        if fixed_sites is None:
            self.ids,self.labels,self.coords = state.arrays()
        else:
            require(fixed_sites.atom_type not in self.types,
                    'The fixed-site interstitial type cannot be active in SGC')
            self.ids,self.labels,self.coords = fixed_sites.host_ids,fixed_sites.host_types,fixed_sites.host_xyz
        self.pool = np.flatnonzero(np.isin(self.labels,self.types))
        require(len(self.pool)>0,'SGC requires at least one substitutional atom of an active type')
        self.spectators = np.flatnonzero(~np.isin(self.labels,self.types))
        self.spectator_types = self.labels[self.spectators].copy()
        self.initial = np.bincount(self.labels,minlength=state.ntypes+1)
        self.population = {t:int(self.initial[t]) for t in self.types}
        self.species = {t:dict.fromkeys(self.counters,0) for t in self.types}
        self.pairs = {}  # sparse observed directed proposals, not O(number of species²)
        self.accepted=self.rejected=0
        self.proposals=0
        # Accumulate post-attempt abundance without an O(types) loop per move.
        self.pop_sum=dict.fromkeys(self.types,0)
        self.pop_last=dict.fromkeys(self.types,1)

    def audit(self, expected):
        if self.fixed_sites is not None:
            require(np.array_equal(expected[self.spectators],self.spectator_types),
                    'SGC modified a spectator atom')
            self.fixed_sites.audit(self.fixed_sites.occupied, host_types=expected)
            return
        state = self.state
        ids,labels,xyz = state.arrays()
        state.audits += 1
        require(np.array_equal(ids,self.ids) and np.array_equal(labels,expected),
                'SGC transmutation changed atom IDs, total population or unexpected types')
        require(np.array_equal(labels[self.spectators],self.spectator_types),
                'SGC modified a spectator atom')
        state.check_positions(xyz,self.coords)

    def _tally_population(self, t, attempt, dn):
        self.pop_sum[t]+=self.population[t]*(attempt-self.pop_last[t])
        self.pop_last[t]=attempt
        self.population[t]+=dn

    def trial(self,attempt,energy,ln_u,rng,temperature):
        state = self.state
        i=int(self.pool[rng.randrange(len(self.pool))])
        atom_id=int(self.ids[i])
        old=int(self.labels[i])
        require(old in self.type_index,'Active SGC lattice site lost its expected type')
        j=rng.randrange(len(self.types)-1)
        new=self.types[j+(j>=self.type_index[old])]
        expected=self.labels.copy()
        expected[i]=new
        dm=self.mu[new]-self.mu[old]
        saved = trial_snapshot(state)
        state.transmute(atom_id,old,new)
        trial_energy=trial_score(state,saved,energy)
        if state.validation: self.audit(expected)
        delta=trial_energy-energy
        alpha=log_acceptance(delta,1,dm,temperature)
        require(math.isfinite(delta) and not math.isnan(alpha),'Nonfinite SGC energy difference')
        pair=self.pairs.setdefault((old,new),[0,0])
        pair[0]+=1
        self.species[old]['from_attempts']+=1
        self.species[new]['to_attempts']+=1
        if ln_u<alpha:
            self.labels=expected
            if self.fixed_sites is not None:
                self.fixed_sites.host_types=expected
            self._tally_population(old,attempt,-1)
            self._tally_population(new,attempt,+1)
            self.species[old]['from_accepted']+=1
            self.species[new]['to_accepted']+=1
            pair[1]+=1
            self.accepted+=1
            energy,decision,state_type=trial_energy,'accepted',new
        else:
            if saved is not None: state.restore_snapshot(saved,energy)
            else:
                state.transmute(atom_id,new,old)
            if state.validation: self.audit(self.labels)
            if saved is None: state.rejected_trial(energy)
            self.rejected+=1
            decision,state_type='rejected',old
        self.proposals+=1
        return energy,[attempt,atom_id,old,new,state_type,decision,delta,dm,alpha,ln_u,energy,
                       self.population[old],self.population[new]]

    def finish(self,out):
        self.audit(self.labels)
        final=np.bincount(self.labels,minlength=self.state.ntypes+1)
        require(sum(self.population.values())==len(self.pool) and all(self.population[t]==final[t] for t in self.types),
                'SGC active-site population accounting failed')
        require(self.accepted+self.rejected==self.proposals and sum(v[0] for v in self.pairs.values())==self.proposals and
                sum(v[1] for v in self.pairs.values())==self.accepted,
                'SGC directed transition accounting failed')
        means = {}
        with output_file(out/'species_audit.csv',self.state) as f:
            w=csv.writer(f)
            w.writerow(['atom_type','active','delta_mu_eV','initial_count','final_count','mean_post_attempt_count',*self.counters])
            for t in range(1,self.state.ntypes+1):
                active=t in self.type_index
                if active:
                    tally=self.species[t]
                    require(int(final[t])-int(self.initial[t])==tally['to_accepted']-tally['from_accepted'],
                            f'SGC population flow does not balance for type {t}')
                    mean=((self.pop_sum[t]+self.population[t]*(self.proposals+1-self.pop_last[t]))/self.proposals
                          if self.proposals else None)
                else:
                    tally=dict.fromkeys(self.counters,0)
                    mean=int(final[t])
                means[str(t)]=mean
                w.writerow([t,int(active),self.mu.get(t,''),int(self.initial[t]),int(final[t]),mean,
                            *(tally[k] for k in self.counters)])
        with output_file(out/'transition_audit.csv',self.state) as f:
            w=csv.writer(f)
            w.writerow(['old_type','new_type','attempts','accepted','rejected'])
            for (old,new),(attempts,accepted) in sorted(self.pairs.items()):
                w.writerow([old,new,attempts,accepted,attempts-accepted])
        return {'atom_count':len(self.ids),'active_atom_count':len(self.pool),'spectator_atom_count':len(self.spectators),
                'active_types':list(self.types),'reference_type':self.reference,'delta_mu_eV':{str(t):self.mu[t] for t in self.types},
                'accepted_transmutations':self.accepted,'rejected_transmutations':self.rejected,
                'type_populations_initial':{str(t):int(self.initial[t]) for t in range(1,self.state.ntypes+1)},
                'type_populations_final':{str(t):int(final[t]) for t in range(1,self.state.ntypes+1)},
                'mean_post_attempt_type_populations':means,'observed_directed_pairs':len(self.pairs)}


def _relative_manifest(rel):
    require(isinstance(rel,str) and rel and '\x00' not in rel, 'Missing fixed-site catalog path')
    path = Path(rel)
    require(not path.is_absolute() and '..' not in path.parts, 'Site catalog path must be job-relative')
    job = Path.cwd().resolve()
    target = (job / path).resolve()
    require(job in target.parents and target.is_file(), 'Site catalog is missing or resolves outside the exported job')
    content = target.read_bytes()
    try:
        parsed = json.loads(content)
    except (UnicodeError, ValueError) as e:
        raise StageError('Could not parse the fixed-site catalog JSON') from e
    return parsed, hashlib.sha256(content).hexdigest(), target


def _neighbors(coords, lo, hi, periodic, cutoff):
    """Deduplicate sites and build the hard-conflict graph in box metric."""
    radius = max(cutoff, 1e-6)
    L = hi - lo
    bins = np.clip(np.floor(L / radius), 1, 2**30).astype(int)
    bucket = {}
    for i, xyz in enumerate(coords):
        cell = tuple(np.minimum(bins-1, np.floor((xyz-lo)/L*bins).astype(int)))
        bucket.setdefault(cell, []).append(i)
    offsets = tuple(itertools.product((-1,0,1), repeat=3))
    graph = [set() for _ in coords]
    checks = conflicts = 0
    for cell, indices in bucket.items():
        nearby = set()
        for d in offsets:
            q = [c + v for c,v in zip(cell,d)]
            if any(not periodic[k] and not 0 <= q[k] < bins[k] for k in range(3)):
                continue
            nearby.add(tuple(q[k] % bins[k] if periodic[k] else q[k] for k in range(3)))
        js = [j for key in nearby for j in bucket.get(key,())]
        for i in indices:
            peers = [j for j in js if j > i]
            if not peers:
                continue
            checks += len(peers)
            require(checks <= MAX_NEIGHBOR_CHECKS,'Too many nearby site pairs; reduce the catalog or exclusion radius')
            delta = coords[peers] - coords[i]
            delta[:,periodic] -= L[periodic] * np.rint(delta[:,periodic]/L[periodic])
            distances2 = np.einsum('ij,ij->i',delta,delta)
            require(np.all(distances2 > 1e-12), 'Duplicate fixed sites in the declared box metric')
            clash = np.flatnonzero(distances2 < cutoff*cutoff)
            conflicts += len(clash)
            require(conflicts <= MAX_CONFLICT_PAIRS,'Too many excluded site pairs; reduce the catalog or exclusion radius')
            for at in clash:
                j = peers[int(at)]
                graph[i].add(j)
                graph[j].add(i)
    return tuple(frozenset(x) for x in graph)


def _central_scope_geometry(manifest, lo, hi, sites, positions, required=False):
    search = manifest.get('search')
    ignored = isinstance(search,dict) and search.get('ignore_pbc_gb') is True
    require(ignored or not required,
            'Fixed-site job requires the catalog with Ignore PBC GB enabled')
    if not ignored:
        return False
    planes = manifest.get('nominal_boundary_y_A')
    width = number(search.get('half_width_A'),'central search band half-width',0)
    require(manifest['pbc'][1] is True and width>0
            and manifest.get('nominal_boundary_roles')==['periodic-seam','central']
            and search.get('excluded_periodic_boundary_indices')==[0]
            and search.get('include_grain_interior') is False
            and isinstance(planes,list) and len(planes)==2
            and abs(number(planes[0],'seam plane')-lo[1])<=1e-7
            and abs(number(planes[1],'central plane')-(lo[1]+hi[1])/2)<=1e-7,
            'Invalid central grain boundary site catalog scope')
    y=positions[:,1]
    d=np.abs(y-planes[1])
    require(all(s.get('region')=='grain-boundary' and s.get('nominal_boundary_index')==1 for s in sites)
            and np.all(d<=width+1e-7) and np.all(d<np.minimum(y-lo[1],hi[1]-y)),
            'Ignore PBC GB catalog contains a site outside the central grain boundary')
    return True


class FixedSites:
    header = ['attempt','site_id','reserved_atom_id','proposal','decision','N_before','N_after',
              'delta_E_eV','log_alpha','ln_u','state_E_eV','catalog_size']
    counters = ('insert_attempts','delete_attempts','insert_accepted','delete_accepted','hard_exclusions','reinsertions')

    def __init__(self, state, spec, *, require_host_reference=False):
        self.state = state
        self.atom_type = integer(spec.get('interstitial_type'),'interstitial type')
        require(self.atom_type <= state.ntypes, 'Interstitial type must be available in initialized LAMMPS')
        self.mu = number(spec.get('mu_eV'),'chemical potential in eV')
        self.cutoff = number(spec.get('exclusion_A',0),'hard exclusion distance in Å',0)
        require(self.cutoff <= 1e6,'Hard exclusion exceeds the supported distance in Å')
        manifest, self.sha, self.manifest_path = _relative_manifest(spec.get('site_manifest'))
        require(isinstance(manifest,dict) and manifest.get('schema') in ('simsforge.interstitial-sites.v1','simsforge.adsorption-sites.v1'),
                'Unsupported fixed-site catalog schema')
        self.catalog_schema=manifest['schema']
        self.surface=self.catalog_schema=='simsforge.adsorption-sites.v1'
        lo,hi,periodic = state.box
        if self.surface:
            require(manifest.get('frame')=='slab-normal-z' and np.array_equal(periodic,[True,True,False]),'Adsorption requires a p p f slab')
            self.area=float((hi[0]-lo[0])*(hi[1]-lo[1]))
        flags = manifest.get('pbc')
        require(isinstance(flags,list) and len(flags)==3 and all(type(x) is bool for x in flags) and
                np.array_equal(flags,periodic),'Site catalog boundary flags differ from the LAMMPS box')
        bounds = manifest.get('bounds')
        require(isinstance(bounds,dict),'Missing site catalog bounds')
        for key, actual in [('lo',lo),('hi',hi)]:
            x = bounds.get(key)
            require(isinstance(x,list) and len(x)==3 and
                    np.allclose([number(v,'catalog box bound') for v in x],actual,atol=BOX_TOL_A,rtol=0),
                    'Site catalog bounds differ from the initialized LAMMPS box')
        sites = manifest.get('sites')
        require(isinstance(sites,list) and 0 < len(sites) <= MAX_SITES and all(isinstance(s,dict) for s in sites),
                f'Site catalog must have 1 to {MAX_SITES} site records')
        self.keys = tuple(s.get('id') for s in sites)
        self.sides=tuple(s.get('side','') for s in sites)
        self.kinds=tuple(s.get('kind','') for s in sites)
        if self.surface:
            require(all(x in ('upper','lower') for x in self.sides) and all(isinstance(x,str) and x for x in self.kinds),'Invalid surface site labels')
        require(all(isinstance(k,str) and 0<len(k)<=128 and '\n' not in k and '\r' not in k for k in self.keys) and
                len(set(self.keys))==len(self.keys),'Site IDs must be unique, nonempty strings')
        require(all(s.get('occupancy') is None for s in sites),
                'Use the original immutable empty-site catalog; live occupancy comes from LAMMPS')
        if 'insertion_site_ids' in manifest:
            require(manifest['insertion_site_ids']==list(self.keys),'Empty catalog insertion IDs do not match its ordered sites')
        if 'deletion_sites' in manifest:
            require(manifest['deletion_sites']==[],'Empty catalog must not declare existing interstitials')
        positions = [s.get('position_A') for s in sites]
        require(all(isinstance(q,list) and len(q)==3 for q in positions),'Each site requires three position_A coordinates')
        self.xyz = np.asarray([[number(v,'fixed site coordinate') for v in q] for q in positions],dtype=float)
        require(np.all(self.xyz >= lo) and np.all(self.xyz < hi),'Fixed site positions must be inside the half-open LAMMPS box')
        self.ignore_pbc_gb = _central_scope_geometry(manifest,lo,hi,sites,self.xyz,spec.get('ignore_pbc_gb') is True)
        self.conflicts = _neighbors(self.xyz,lo,hi,periodic,self.cutoff)
        self.host_max = integer(manifest.get('host_id_max'),'catalog maximum host ID')
        self.n_host = integer(manifest.get('host_atom_count'),'catalog host atom count')
        ids,types,xyz = state.arrays()
        require(self.host_max + len(sites) <= np.iinfo(ids.dtype).max,
                'Reserved interstitial IDs exceed this LAMMPS build’s atom-ID range')
        self.reserved = np.arange(self.host_max+1,self.host_max+1+len(sites),dtype=ids.dtype)
        mask = ids <= self.host_max
        self.host_ids,self.host_types,self.host_xyz = ids[mask],types[mask],xyz[mask]
        require(len(self.host_ids)==self.n_host and self.host_ids[-1]==self.host_max and
                np.all(self.host_types!=self.atom_type),'Host ID/count/type layout does not match the catalog')
        if require_host_reference or self.surface or manifest.get('host_reference') is not None:
            ref=manifest.get('host_reference')
            require(isinstance(ref,list) and len(ref)==self.n_host and
                    all(isinstance(row,list) and len(row)==4 for row in ref),
                    'Fixed-site MC requires the original host coordinates in the fixed-site catalog')
            rr=sorted(ref,key=lambda row:integer(row[0],'catalog host atom ID'))
            require(all(row[0]==int(id_) for row,id_ in zip(rr,self.host_ids)),
                    'Fixed-site catalog host IDs do not match initialized host')
            xyz_ref=np.asarray([[number(v,'catalog host coordinate') for v in row[1:]] for row in rr])
            dr=self.host_xyz-xyz_ref
            lengths=(hi-lo)[periodic]
            dr[:,periodic]-=lengths*np.rint(dr[:,periodic]/lengths)
            require(np.all(np.abs(dr)<=1e-7),
                    'Fixed-site catalog host positions do not match initialized host')
        inserted = ids[~mask]
        require(np.all((inserted > self.host_max)&(inserted<=self.host_max+len(self.keys))),
                'Found atoms outside the immutable host and reserved site ID ranges')
        self.occupied = {int(q)-self.host_max-1 for q in inserted}
        self.initial = len(self.occupied)
        require(not self.surface or self.initial==0,'Adsorption catalog must start empty')
        self.tallies = [dict.fromkeys(self.counters,0) for _ in self.keys]
        self.boundary_indices = tuple(s.get('nominal_boundary_index','') for s in sites)
        self.min_n = self.max_n = self.initial
        self.sum_n = 0
        self.proposals = 0

    def audit(self, occupied, *, host_types=None):
        if host_types is None:
            host_types = self.host_types
        state = self.state
        ids,types,xyz = state.arrays()
        state.audits += 1
        n = self.n_host
        chosen = sorted(occupied)
        require(len(ids)==n+len(chosen) and np.array_equal(ids[:n],self.host_ids) and
                np.array_equal(types[:n],host_types) and np.array_equal(ids[n:],self.reserved[chosen]) and
                np.all(types[n:]==self.atom_type),'Host/site identity or interstitial occupancy failed audit')
        expected = np.concatenate((self.host_xyz,self.xyz[chosen]))
        if getattr(state,'relaxation',None) is None:
            state.check_positions(xyz,expected)
        else:
            state.assert_box()
            lo,hi,periodic=state.box
            if chosen:
                dr=xyz[n:]-expected[n:]
                dr[:,periodic]-=(hi-lo)[periodic]*np.rint(dr[:,periodic]/(hi-lo)[periodic])
                state.max_site_displacement=max(state.max_site_displacement,float(np.max(np.linalg.norm(dr,axis=1))))
        require(not any(self.conflicts[i]&occupied for i in chosen),'Current state violates the hard site exclusion')

    def trial(self,attempt,energy,ln_u,rng,temperature):
        state = self.state
        i = rng.randrange(len(self.keys))
        filled = i in self.occupied
        mode,dn = ('delete',-1) if filled else ('insert',1)
        tally=self.tallies[i]
        tally[f'{mode}_attempts']+=1
        before=len(self.occupied)
        atom_id=int(self.reserved[i])
        delta=alpha=''
        if not filled and self.conflicts[i]&self.occupied:
            if state.validation: self.audit(self.occupied)
            tally['hard_exclusions']+=1
            decision='excluded'
        else:
            proposed=self.occupied^{i}
            saved = trial_snapshot(state)
            original = state.read_atom(atom_id) if filled and saved is None else None
            if filled: state.delete(atom_id)
            else: state.insert(atom_id,self.atom_type,self.xyz[i])
            trial_energy=trial_score(state,saved,energy)
            if state.validation: self.audit(proposed)
            delta=trial_energy-energy
            alpha=log_acceptance(delta,dn,self.mu,temperature)
            require(math.isfinite(delta) and not math.isnan(alpha),'Nonfinite fixed-site energy difference')
            if ln_u<alpha:
                if not filled and tally['delete_accepted']>0: tally['reinsertions']+=1
                tally[f'{mode}_accepted']+=1
                self.occupied=proposed
                energy,decision=trial_energy,'accepted'
            else:
                if saved is not None: state.restore_snapshot(saved,energy)
                else:
                    if filled: state.insert(atom_id,self.atom_type,self.xyz[i],old=original)
                    else: state.delete(atom_id)
                if state.validation: self.audit(self.occupied)
                if saved is None: state.rejected_trial(energy)
                decision='rejected'
        after=len(self.occupied)
        require(after-before==(dn if decision=='accepted' else 0),'Invalid occupancy transition')
        self.proposals+=1
        self.sum_n+=after
        self.min_n=min(self.min_n,after)
        self.max_n=max(self.max_n,after)
        return energy,[attempt,self.keys[i],atom_id,mode,decision,before,after,delta,alpha,ln_u,energy,len(self.keys)]

    def finish(self,out):
        self.audit(self.occupied)
        require(hashlib.sha256(self.manifest_path.read_bytes()).hexdigest()==self.sha,'Fixed-site catalog changed during the run')
        in_count=sum(q['insert_accepted'] for q in self.tallies)
        out_count=sum(q['delete_accepted'] for q in self.tallies)
        require(self.initial+in_count-out_count==len(self.occupied),'Final catalog population failed transition accounting')
        require(sum(q['insert_attempts']+q['delete_attempts'] for q in self.tallies)==self.proposals,
                'Site proposal accounting failed')
        with output_file(out/'site_audit.csv',self.state) as f:
            w=csv.writer(f)
            w.writerow(['site_id','reserved_atom_id','boundary_index',*self.counters,'occupied_at_end',*(['surface_side','site_kind'] if self.surface else [])])
            for i,key in enumerate(self.keys):
                w.writerow([key,int(self.reserved[i]),self.boundary_indices[i],
                            *(self.tallies[i][k] for k in self.counters),int(i in self.occupied),*([self.sides[i],self.kinds[i]] if self.surface else [])])
        occupied=[{'site_id':self.keys[i],'atom_id':int(self.reserved[i])} for i in sorted(self.occupied)]
        surface_data={}
        if self.surface:
            groups={}
            for i,(side,kind) in enumerate(zip(self.sides,self.kinds)):
                g=groups.setdefault((side,kind),{'side':side,'kind':kind,'sites':0,'occupied':0})
                g['sites']+=1
                g['occupied']+=int(i in self.occupied)
            surface_data={'surface_area_A2_per_face':self.area,'surface_occupancy':[
                {**g,'occupied_site_fraction':g['occupied']/g['sites']} for g in groups.values()]}
        return {'site_catalog_schema':self.catalog_schema,**surface_data,'host_atoms':self.n_host,'interstitial_type':self.atom_type,'site_catalog_sha256':self.sha,
                'initial_catalog_sites':len(self.keys),'final_catalog_sites':len(self.keys),
                'mu_eV':self.mu,'exclusion_A':self.cutoff,'initial_interstitials':self.initial,
                'final_interstitials':len(self.occupied),'accepted_insertions':in_count,'accepted_deletions':out_count,
                'rejected_hard_conflicts':sum(q['hard_exclusions'] for q in self.tallies),
                'accepted_reinsertions':sum(q['reinsertions'] for q in self.tallies),
                'final_occupancy':occupied,'occupancy_range':[self.min_n,self.max_n],
                'mean_post_attempt_occupancy':self.sum_n/self.proposals if self.proposals else None,
                **({'ignore_pbc_gb':True} if self.ignore_pbc_gb else {})}



class HybridSGCGCMC:
    """Two symmetric kernels on the same frozen substitutional/void state.

    A state-independent Bernoulli draw selects the kernel. Thus the two
    detailed-balance kernels target exp[-beta*(U - sum(delta_mu*N) - mu_I*N_I)]
    with one temperature and no composition-dependent selection correction.
    """
    header = ['attempt','move_family','proposal','decision','atom_id','site_id',
              'old_type','proposed_type','state_type','N_before','N_after',
              'old_type_count_after','proposed_type_count_after','delta_E_eV',
              'chemical_work_eV','log_alpha','ln_u','state_E_eV']

    def __init__(self, state, spec):
        self.gc_fraction = number(spec.get('gc_move_fraction'),'GC move fraction')
        require(0 < self.gc_fraction < 1, 'Hybrid GC move fraction must be strictly between 0 and 1')
        self.gc = FixedSites(state,spec,require_host_reference=True)
        require(not self.gc.occupied,'Hybrid MC must start from an empty interstitial catalog')
        self.sgc = SemiGrandCanonical(state,spec,fixed_sites=self.gc)
        names=spec.get('element_by_type')
        if names is not None:
            require(isinstance(names,dict),'Hybrid MC element mapping must be an object')
            symbols=[names.get(str(t)) for t in (*self.sgc.types,self.gc.atom_type)]
            require(all(isinstance(v,str) and v for v in symbols) and len(set(symbols))==len(symbols),
                    'Hybrid MC requires chemically distinct SGC species and GC interstitial')

    @property
    def labels(self):
        return self.sgc.labels

    def audit(self, expected):
        self.sgc.audit(expected)

    def trial(self, attempt, energy, ln_u, rng, temperature):
        if rng.random() < self.gc_fraction:
            energy,row=self.gc.trial(attempt,energy,ln_u,rng,temperature)
            _,site,atom,proposal,decision,before,after,dE,log_alpha,_,_,_=row
            work=self.gc.mu*(1 if proposal=='insert' else -1)
            return energy,[attempt,'gcmc',proposal,decision,atom,site,'','','',
                           before,after,'','',dE,work,log_alpha,ln_u,energy]
        n=len(self.gc.occupied)
        # The SGC kernel's occupancy statistic uses its own attempted moves.
        # The published trace instead keeps global, consecutive attempt IDs.
        energy,row=self.sgc.trial(self.sgc.proposals+1,energy,ln_u,rng,temperature)
        _,atom,old,new,current,decision,dE,work,log_alpha,_,_,old_count,new_count=row
        return energy,[attempt,'sgc','transmute',decision,atom,'',old,new,current,
                       n,n,old_count,new_count,dE,work,log_alpha,ln_u,energy]

    def finish(self, out):
        s=self.sgc.finish(out)
        g=self.gc.finish(out)
        s['host_mean_after_sgc_attempt_type_populations']=s.pop('mean_post_attempt_type_populations')
        g['mean_interstitial_occupancy_after_gcmc_attempt']=g.pop('mean_post_attempt_occupancy')
        return {**s,**g,'gc_move_fraction':self.gc_fraction,
                'sgc_attempts':self.sgc.proposals,'gcmc_attempts':self.gc.proposals}


class HybridCanonicalGCMC(HybridSGCGCMC):
    def __init__(self,state,spec):
        self.gc_fraction=number(spec.get('gc_move_fraction'),'GC move fraction')
        require(0<self.gc_fraction<1,'Invalid GC move fraction')
        self.gc=FixedSites(state,spec,require_host_reference=True)
        require(not self.gc.occupied,'Start with empty interstitial sites')
        self.sgc=Canonical(state,spec,fixed_sites=self.gc)
        require(self.gc.atom_type not in self.sgc.types,'GC type cannot be swapped')
        names=spec.get('element_by_type')
        if names is not None:
            require(isinstance(names,dict),'Hybrid element mapping must be an object')
            labels=[names.get(str(t)) for t in (*self.sgc.types,self.gc.atom_type)]
            require(all(isinstance(v,str) and v for v in labels) and len(set(labels))==len(labels),'Hybrid species must be chemically distinct')

    def trial(self,attempt,energy,ln_u,rng,temperature):
        if rng.random()<self.gc_fraction:
            energy,row=self.gc.trial(attempt,energy,ln_u,rng,temperature)
            _,site,atom,proposal,decision,before,after,dE,alpha,_,_,_=row
            return energy,[attempt,'gcmc',proposal,decision,atom,site,'','','',before,after,'','',dE,self.gc.mu*(1 if proposal=='insert' else -1),alpha,ln_u,energy]
        energy,row=self.sgc.trial(attempt,energy,ln_u,rng,temperature)
        _,a,t,b,u,decision,dE,alpha,_,_=row
        n=len(self.gc.occupied)
        return energy,[attempt,'canonical','swap',decision,a,'',t,u,u if decision=='accepted' else t,n,n,int(self.sgc.all_types[t]),int(self.sgc.all_types[u]),dE,0,alpha,ln_u,energy]

    def finish(self,out):
        return {**self.sgc.finish(out),**self.gc.finish(out),'gc_move_fraction':self.gc_fraction,'canonical_attempts':self.sgc.accepted+self.sgc.rejected,'gcmc_attempts':self.gc.proposals}


class CombinedMoves(HybridSGCGCMC):
    # Fixed probabilities; swaps are symmetric conditional on current counts.
    header = HybridSGCGCMC.header + ['second_atom_id']
    def __init__(self,state,spec):
        self.gc = None
        self.gc_fraction = 0.0
        if spec['kind']=='hybrid_c_sgc_gcmc':
            super().__init__(state,spec)
        else:
            self.sgc=SemiGrandCanonical(state,spec)
        self.swap_fraction=number(spec.get('swap_move_fraction'),'Swap fraction')
        require(0<self.swap_fraction<1,'Invalid swap fraction')
        self.swap_types=tuple(spec['swap_types'])
        require(len(self.swap_types)==2 and len(set(self.swap_types))==2 and all(t in self.sgc.types for t in self.swap_types),'Swap types must belong to SGC pool')
        self.swap_attempts=self.swap_accepted=self.swap_unavailable=0
    def trial(self,attempt,energy,ln_u,rng,temperature):
        if self.gc is not None and rng.random()<self.gc_fraction:
            energy,row=self.gc.trial(attempt,energy,ln_u,rng,temperature)
            _,site,atom,proposal,decision,before,after,dE,alpha,_,_,_=row
            return energy,[attempt,'gcmc',proposal,decision,atom,site,'','','',before,after,'','',dE,self.gc.mu*(1 if proposal=='insert' else -1),alpha,ln_u,energy,'']
        n=len(self.gc.occupied) if self.gc is not None else 0
        if rng.random()>=self.swap_fraction:
            energy,row=self.sgc.trial(self.sgc.proposals+1,energy,ln_u,rng,temperature)
            _,atom,old,new,current,decision,dE,work,alpha,_,_,oc,nc=row
            return energy,[attempt,'sgc','transmute',decision,atom,'',old,new,current,n,n,oc,nc,dE,work,alpha,ln_u,energy,'']
        self.swap_attempts+=1
        h=self.sgc; t,u=self.swap_types
        a,b=(np.flatnonzero(h.labels==x) for x in (t,u))
        if not len(a) or not len(b):
            self.swap_unavailable+=1
            return energy,[attempt,'canonical','swap','unavailable','','',t,u,'',n,n,len(a),len(b),0,0,'',ln_u,energy,'']
        i,j=int(rng.choice(a)),int(rng.choice(b)); ai,aj=int(h.ids[i]),int(h.ids[j])
        expected=h.labels.copy(); expected[i],expected[j]=expected[j],expected[i]
        saved=trial_snapshot(h.state)
        h.state.swap(ai,aj); trial=trial_score(h.state,saved,energy)
        if h.state.validation: h.audit(expected)
        dE=trial-energy; alpha=log_acceptance(dE,0,0,temperature)
        require(math.isfinite(dE) and not math.isnan(alpha),'Nonfinite swap energy')
        if ln_u<alpha:
            h.labels=expected
            if self.gc is not None:self.gc.host_types=expected
            self.swap_accepted+=1; energy=trial; decision='accepted'
        else:
            if saved is not None: h.state.restore_snapshot(saved,energy)
            else:
                h.state.swap(ai,aj)
            if h.state.validation: h.audit(h.labels)
            if saved is None: h.state.rejected_trial(energy)
            decision='rejected'
        return energy,[attempt,'canonical','swap',decision,ai,'',t,u,u if decision=='accepted' else t,n,n,len(a),len(b),dE,0,alpha,ln_u,energy,aj]
    def finish(self,out):
        s=self.sgc.finish(out)
        s['host_mean_after_sgc_attempt_type_populations']=s.pop('mean_post_attempt_type_populations')
        if self.gc is not None:
            g=self.gc.finish(out); g['mean_interstitial_occupancy_after_gcmc_attempt']=g.pop('mean_post_attempt_occupancy'); s.update(g)
        return {**s,'swap_types':list(self.swap_types),'swap_move_fraction':self.swap_fraction,'gc_move_fraction':self.gc_fraction,'canonical_attempts':self.swap_attempts,'accepted_swaps':self.swap_accepted,'unavailable_swaps':self.swap_unavailable,'rejected_swaps':self.swap_attempts-self.swap_accepted-self.swap_unavailable,'sgc_attempts':self.sgc.proposals,'gcmc_attempts':self.gc.proposals if self.gc is not None else 0}


def initialize_composition(state, spec, seed):
    """Reassign binary labels once, independently of the MC RNG, on verified frozen sites."""
    request=spec['composition_initialization']
    require(spec['kind'] in ('sgc_transmute','hybrid_c_sgc') and request['policy']=='target_offset_v1',
            'Unsupported composition initialization.')
    solute,ref=request['solute_type'],request['reference_type']
    fraction=number(request['fraction'],'initial solute fraction',0)
    require(fraction<=1 and solute!=ref and set(spec['active_types'])=={solute,ref}
            and spec['reference_type']==ref and max(solute,ref)<=state.ntypes,
            'Invalid binary composition initialization.')
    ids,old,coords=state.arrays()
    require(np.all(state.box[2]) and np.isin(old,[solute,ref]).all(),
            'Composition initialization requires fully periodic active bulk.')
    n=len(ids)
    count=min(n,max(0,math.floor(n*fraction+0.5)))
    init_seed=seed ^ 0x53464743
    # Sorted global IDs provide identical assignments regardless of MPI rank layout.
    labels=None
    if state.rank==0:
        labels=np.full(n,ref,dtype=old.dtype)
        labels[:count]=solute
        random.Random(init_seed).shuffle(labels)
    if state.comm is not None:
        labels=state.comm.bcast(labels,root=0)
    state.assign_types(ids, labels)
    found,types,xyz=state.arrays()
    require(np.array_equal(found,ids) and np.array_equal(types,labels),
            'Composition initialization did not reach requested populations.')
    state.check_positions(xyz,coords)
    return {**request,'seed':init_seed,'actual_solute_count':count,'atom_count':n}


def run_stage(lmp, spec, output_dir, comm=None, rotate_log=None):
    """Legacy entry point: the native instance stays alive across stages."""
    return _run_stage(lambda: LammpsState(lmp, comm), spec, output_dir, rotate_log)


def run_state_stage(state, spec, output_dir):
    """Run the same kernels on a supplied atomic-state adapter.

    Experimental adapter API; not an endorsement of a calculator for MC.
    Failed stages are not resumable in the same in-memory state.
    """
    def prepare():
        state.box = state.read_box()
        state.initialize_audit()
        return state
    return _run_stage(prepare, spec, output_dir)


def _run_stage(make_state, spec, output_dir, rotate_log=None):
    """One audited stage; adapter exceptions abort, never silently continue."""
    require(isinstance(spec,dict),'MC stage specification must be an object')
    stage_id=spec.get('id')
    require(isinstance(stage_id,str) and stage_id.strip(),'MC stage requires an ID')
    kind=spec.get('kind')
    strategies={'canonical_swap':Canonical,'fixed_site_gcmc':FixedSites,'sgc_transmute':SemiGrandCanonical,'hybrid_sgc_gcmc':HybridSGCGCMC,'hybrid_c_gcmc':HybridCanonicalGCMC,'hybrid_c_sgc':CombinedMoves,'hybrid_c_sgc_gcmc':CombinedMoves}
    require(isinstance(kind,str) and kind in strategies,'Unknown MC stage kind')
    attempts=integer(spec.get('attempts'),'attempt count')
    snapshot_every=integer(spec.get('snapshot_every',0),'snapshot interval',0)
    trace_format=spec.get('trace_format','csv')
    require(trace_format in ('csv','gzip','scientific'),'Unknown MC trace retention format')
    observables_every=integer(spec.get('observables_every',0),'observable interval',0)
    temperature=number(spec.get('temperature_K'),'temperature in K',1e-12)
    seed=integer(spec.get('seed'),'random seed',0)
    out=Path(output_dir)
    out.mkdir(parents=True,exist_ok=True)
    for name in ('moves.csv','moves.csv.gz','history.csv.gz','observables.csv','summary.json','summary.json.tmp','site_audit.csv','species_audit.csv','transition_audit.csv','error.json','error.json.tmp'):
        require(not (out/name).exists(),f'MC stage output already exists: {out/name}')
    completed=0
    start=time.perf_counter()
    state=None
    try:
        state=make_state()
        state.validation = spec.get('validation_mode', False)
        require(type(state.validation) is bool, 'validation_mode must be boolean')
        state.rollback_interval = 1 if state.validation else 0
        if state.comm is not None: state.comm.Barrier()
        rng=SharedRandom(seed,state)
        initialization=None
        if spec.get('composition_initialization') is not None:
            initialization=initialize_composition(state,spec,seed)
        if spec.get('site_canonical') is not None:
            require(kind=='canonical_swap' and spec.get('csro') is None,'Site-aware canonical MC requires a standalone canonical stage; analyze CSRO afterwards')
            from .site_canonical import SiteCanonical
            handler=SiteCanonical(state,spec)
        else:
            handler=strategies[kind](state,spec)
        gc_mode=spec.get('gc_sampling','static')
        require(gc_mode in ('static','relaxation-assisted'),'Unknown GC sampling mode')
        initial_relaxation=None
        if gc_mode=='relaxation-assisted':
            require(kind in ('fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc'),
                    'Relaxation-assisted sampling requires a GC stage')
            # Full MPI rollback recreates atomic records. Persistent group masks
            # or fix-owned per-atom data cannot be reconstructed by that API.
            state.validate_relaxation()
            from .gc_reference import minimize,settings
            state.relaxation=settings(spec.get('gc_minimization'))
            initial_relaxation=minimize(state,state.relaxation)
            energy=initial_relaxation['energy_eV']
        else:
            energy=state.score()
        initial_energy=energy
        handler.audit(handler.occupied if kind=='fixed_site_gcmc' else handler.labels)
        trace=None
        if spec.get('csro') is not None and state.rank==0:
            require(kind=='canonical_swap','CSRO can only sample canonical swaps.')
            from .csro import Trace
            trace=Trace(handler,spec['csro'])
        pairs=None
        pair_meta=None
        if state.rank==0 and 'csro_geometry' in spec:
            reason=None
            if not observables_every:
                reason='MC interval observables disabled.'
            elif gc_mode!='static':
                reason='Fixed-geometry pair order is not supported for relaxation-assisted moves.'
            else:
                from .csro_pairs import PairTrace
                try:
                    pairs=PairTrace(handler,spec,out,observables_every,attempts)
                except (ValueError,RuntimeError,MemoryError) as exc:
                    reason=str(exc)
            if reason is not None:
                pair_meta={'schema':'simsforge.mc-pair-order.v1','status':'unavailable','reason':reason}
        move_name = {'scientific':'history.csv.gz','gzip':'moves.csv.gz','csv':'moves.csv'}[trace_format]
        counts = None
        if observables_every:
            _, types, _ = state.arrays()
            counts = dict(enumerate(np.bincount(types,minlength=state.ntypes+1)[1:],1))
        with ExitStack() as stack:
            f=stack.enter_context(output_file(out/move_name,state))
            observables = None
            if observables_every and state.rank==0:
                obs=stack.enter_context(output_file(out/'observables.csv',state))
                potentials = dict(spec.get('delta_mu_eV') or {})
                if spec.get('interstitial_type') is not None:
                    potentials[str(spec['interstitial_type'])] = spec['mu_eV']
                observables=BlockObservables(obs,handler.header,counts,spec.get('interstitial_type'),observables_every,potentials)
            if trace is not None:
                trace.attach(stack)
            if pairs is not None:
                pairs.attach(stack)
                pairs.sample(0)
            history = ScientificHistory(f,handler.header) if trace_format=='scientific' else None
            w = None if history else csv.writer(f)
            if w is not None: w.writerow(handler.header)
            for attempt in range(1,attempts+1):
                u=rng.random()
                ln_u=math.log(u) if u else -math.inf
                energy,row=handler.trial(attempt,energy,ln_u,rng,temperature)
                if history is not None: history.record(row)
                elif state.rank==0: w.writerow(row)
                if observables is not None: observables.record(row)
                if trace is not None:
                    trace.sample(attempt,handler.labels)
                if pairs is not None:
                    pairs.sample(attempt)
                completed=attempt
                if snapshot_every and attempt % snapshot_every == 0 and not (trace_format=='scientific' and attempt==attempts and spec.get('final_structure_only')):
                    if state.dirty_energy: state.verify_accepted_energy(energy)
                    state.write_snapshot(out/f'snapshot_{attempt:09d}.dump')
                if rotate_log is not None and attempt < attempts and attempt % 10000 == 0:
                    rotate_log(attempt)
            if observables is not None: observables.flush()
        state.verify_accepted_energy(energy)
        extra=handler.finish(out)
        if trace is not None:
            trace.finish()
        summary={'schema':'simsforge.mc-stage-summary.v1','id':stage_id,'kind':kind,'attempts':attempts,
                 'temperature_K':temperature,'seed':seed,**state.version_metadata(),
                 'initial_energy_eV':initial_energy,'final_energy_eV':energy,'state_audits':state.audits,
                 'max_position_drift_A':state.max_drift,'max_rollback_error_eV':state.max_rollback,**extra,
                 'move_trace':move_name,'observables_every':observables_every}
        if pairs is not None:
            pair_meta=pairs.finish()
        if pair_meta is not None:
            summary['csro_recording']=pair_meta
        if spec.get('interstitial_type') is not None:
            summary['gc_sampling']=gc_mode
            if spec.get('reservoir_reference'):
                summary['reservoir_reference']=spec['reservoir_reference']
            if initial_relaxation is not None:
                summary.update(gc_minimization=state.relaxation,initial_relaxation=initial_relaxation,
                               relaxation_calls=state.relaxation_calls,
                               audited_site_displacement_A=state.max_site_displacement,
                               sampling_model='path-dependent minimized-energy approximation',
                               rollback_policy='collective-full-atomic-snapshot' if state.comm is not None else 'serial-full-atomic-snapshot')
        if trace_format=='scientific':
            summary['history_schema']='simsforge.mc-state-history.v1'
            if spec.get('final_structure_only'): summary['final_structure_only']=True
        if spec.get('element_by_type'):
            summary['element_by_type'] = spec['element_by_type']
        if initialization is not None:
            summary['composition_initialization']=initialization
        summary.update(validation_mode=state.validation, rollback_audit_every=state.rollback_interval,
                       rollback_count=state.rollback_count,
                       rollback_energy_audits=state.rollback_energy_audits)
        elapsed=time.perf_counter()-start
        summary.update(mpi_ranks=state.size,wall_seconds=elapsed,attempts_per_second=attempts/max(elapsed,1e-12),energy_evaluation_seconds=state.score_seconds,energy_evaluations=state.score_calls)
        if state.rank==0: _write_json(out/'summary.json',summary)
        return summary
    except Exception as exc:
        if state is None or state.rank==0: _write_json(out/'error.json',{'schema':'simsforge.mc-stage-error.v1','id':stage_id,'kind':kind,
                   'completed_attempts':completed,'error':str(exc),'continue_in_same_instance':False})
        raise
