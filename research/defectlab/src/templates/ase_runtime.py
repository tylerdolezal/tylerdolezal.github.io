"""Experimental, single-driver ASE backend for simsForge energy/relaxation jobs.

This file is copied to the package root as execute.py. It does not depend on
LAMMPS, launch MPI, download models, or install software. Load only trusted
calculator model files: torch serialization may execute code.
"""
import argparse
import csv
import hashlib
from importlib import metadata
import json
import math
import os
from pathlib import Path
import re
import sys

import numpy as np

SCHEMA = 'simsforge.ase-job.v1'
BACKEND = 'simsforge.backend.v1'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def positive(value, name):
    require(type(value) in (int, float) and math.isfinite(value) and value > 0,
            f'{name} must be finite and positive')
    return float(value)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def load_structure(path, type_mapping, boundary, frozen_ids=()):
    """Read atomic metal-unit LAMMPS data with explicit chemistry and PBC.

    ASE's reader defaults to fully periodic; a LAMMPS data file does not carry
    the boundary command. We require the exported boundary metadata. Normalize
    Cartesian positions to the cell origin, retaining original ID/type arrays
    and the source origin. Orthogonal cells only in this first release.
    """
    from ase.data import atomic_numbers
    from ase.io import read
    from ase.constraints import FixAtoms
    require(isinstance(type_mapping, (list, tuple)) and type_mapping and
            all(isinstance(x, str) and x in atomic_numbers and atomic_numbers[x] > 0 for x in type_mapping),
            'Map every declared LAMMPS atom type to an element')
    require(isinstance(boundary, (list, tuple)) and len(boundary) == 3 and
            all(x in ('p', 'f') for x in boundary),
            'ASE supports fixed and periodic boundaries only; shrink-wrap is not equivalent')
    text = Path(path).read_text(encoding='utf-8')
    declared = re.search(r'^\s*(\d+)\s+atom types\s*(?:#.*)?$', text, re.M)
    count = re.search(r'^\s*(\d+)\s+atoms\s*(?:#.*)?$', text, re.M)
    require(declared is not None and int(declared[1]) == len(type_mapping) and
            count is not None and int(count[1]) > 0, 'Invalid declared atom/type counts')
    require(not re.search(r'^\s*[1-9]\d*\s+(?:bonds|angles|dihedrals|impropers)\b', text, re.M),
            'Molecular topology is unsupported')
    atom_header = re.search(r'^\s*Atoms(?:[ \t]*#[ \t]*(\S+))?[ \t]*$', text, re.M)
    require(atom_header is not None and atom_header[1] in (None, 'atomic'), 'Only atomic LAMMPS data is supported')
    mapping = {i: atomic_numbers[s] for i, s in enumerate(type_mapping, 1)}
    atoms = read(path, format='lammps-data', atom_style='atomic', units='metal',
                 Z_of_type=mapping, sort_by_id=True, read_image_flags=False)
    require(len(atoms) == int(count[1]), 'Atom count mismatch')
    ids, types = atoms.arrays.get('id'), atoms.arrays.get('type')
    require(ids is not None and types is not None and np.all(ids > 0) and
            len(np.unique(ids)) == len(atoms) and np.all((types > 0) & (types <= len(mapping))),
            'Missing or invalid persistent atom IDs/types')
    require(np.array_equal(atoms.numbers, [mapping[int(t)] for t in types]), 'Element/type mapping mismatch')
    require(np.isfinite(atoms.positions).all() and np.isfinite(atoms.cell.array).all() and
            np.allclose(atoms.cell.array, np.diag(atoms.cell.lengths()), rtol=0, atol=1e-12) and
            np.all(atoms.cell.lengths() > 0), 'ASE milestone requires a finite orthogonal cell')
    # ASE versions differ in whether the restricted-box lower bounds are
    # exposed in celldisp. Recover them from the actual header explicitly.
    bounds = []
    for axis in 'xyz':
        m = re.search(r'^\s*(\S+)\s+(\S+)\s+'+axis+r'lo\s+'+axis+r'hi\s*(?:#.*)?$', text, re.M)
        require(m is not None, 'Missing orthogonal LAMMPS box bounds')
        bounds.append([float(m[1]), float(m[2])])
    bounds = np.asarray(bounds)
    origin = bounds[:, 0]
    require(np.isfinite(bounds).all() and np.allclose(bounds[:,1]-origin, atoms.cell.lengths(), rtol=0, atol=1e-10),
            'Box bounds disagree with the ASE cell')
    atoms.positions[:] -= origin
    atoms.set_celldisp(np.zeros(3))
    atoms.pbc = [x == 'p' for x in boundary]
    fixed_axes = ~atoms.pbc
    require(np.all(atoms.positions[:, fixed_axes] >= -1e-8) and
            np.all(atoms.positions[:, fixed_axes] <= atoms.cell.lengths()[fixed_axes]+1e-8),
            'Atoms lie outside a fixed nonperiodic box')
    atoms.info['simsforge_origin_A'] = origin.tolist()
    atoms.info['simsforge_type_mapping'] = list(type_mapping)
    require(isinstance(frozen_ids, (list, tuple)) and all(type(x) is int and x > 0 for x in frozen_ids)
            and len(set(frozen_ids)) == len(frozen_ids) and set(frozen_ids) <= set(map(int, ids))
            and len(frozen_ids) < len(atoms), 'Invalid fixed atom IDs')
    if frozen_ids:
        atoms.set_constraint(FixAtoms(mask=np.isin(ids, frozen_ids)))
    return atoms


class ASEAdapter:
    """Whole-cell eV, Å, eV/Å, and ASE tensile-positive stress in eV/Å³."""
    def __init__(self, atoms, calculator):
        self.atoms = atoms
        self.atoms.calc = calculator

    def score(self):
        e = float(self.atoms.get_potential_energy())
        require(math.isfinite(e), 'Nonfinite whole-cell potential energy')
        return e

    def evaluate(self):
        from ase.calculators.calculator import PropertyNotImplementedError
        energy = self.score()
        # Physical forces, not the zeros introduced by FixAtoms.
        forces = np.asarray(self.atoms.get_forces(apply_constraint=False))
        require(forces.shape == (len(self.atoms), 3) and np.isfinite(forces).all(), 'Invalid forces')
        try:
            stress = np.asarray(self.atoms.get_stress(voigt=False, apply_constraint=False))
        except PropertyNotImplementedError:
            stress = None
        require(stress is None or (stress.shape == (3, 3) and np.isfinite(stress).all()), 'Invalid stress')
        return energy, forces, stress

    def minimize(self, algorithm, fmax, steps, logfile):
        from ase.optimize import BFGS, FIRE
        require(algorithm in ('BFGS', 'FIRE'), 'Unsupported ASE optimizer')
        positive(fmax, 'Force tolerance')
        require(type(steps) is int and 1 <= steps <= 100000, 'Invalid maximum optimizer steps')
        ids = self.atoms.arrays['id'].copy()
        types = self.atoms.arrays['type'].copy()
        cell = self.atoms.cell.array.copy()
        pbc = self.atoms.pbc.copy()
        before = self.atoms.positions.copy()
        fixed = np.concatenate([c.get_indices() for c in self.atoms.constraints]) if self.atoms.constraints else np.array([], dtype=int)
        with {'BFGS': BFGS, 'FIRE': FIRE}[algorithm](self.atoms, logfile=str(logfile)) as opt:
            converged = bool(opt.run(fmax=fmax, steps=steps))
            nsteps = int(opt.nsteps)
        require(np.array_equal(self.atoms.arrays['id'], ids) and np.array_equal(self.atoms.arrays['type'], types)
                and np.array_equal(self.atoms.cell.array, cell) and np.array_equal(self.atoms.pbc, pbc)
                and np.array_equal(self.atoms.positions[fixed], before[fixed]), 'Relaxation changed fixed configuration metadata')
        fixed_axes = ~pbc
        require(np.all(self.atoms.positions[:,fixed_axes] >= -1e-8) and
                np.all(self.atoms.positions[:,fixed_axes] <= self.atoms.cell.lengths()[fixed_axes]+1e-8),
                'Relaxed atoms left the fixed nonperiodic box; increase padding')
        f = np.asarray(self.atoms.get_forces())
        achieved = float(np.max(np.linalg.norm(f, axis=1)))
        require(math.isfinite(achieved), 'Nonfinite final force')
        return {'algorithm': algorithm, 'steps': nsteps, 'target_fmax_eV_A': fmax,
                'achieved_fmax_eV_A': achieved, 'converged': converged and achieved <= fmax}


def single_driver():
    # Check common launcher and scheduler sizes; never launch one copy per rank.
    for key in ('OMPI_COMM_WORLD_SIZE', 'PMI_SIZE', 'PMIX_SIZE', 'MV2_COMM_WORLD_SIZE', 'SLURM_NTASKS'):
        if key in os.environ:
            require(os.environ[key].isdigit() and int(os.environ[key]) == 1,
                    'ASE jobs require exactly one Python driver; '+key+'='+os.environ[key])
    if os.environ.get('PBS_NODEFILE'):
        require(len(Path(os.environ['PBS_NODEFILE']).read_text().splitlines()) == 1,
                'ASE jobs require a single PBS slot')


def validate_spec(spec):
    require(isinstance(spec, dict) and spec.get('schema') == SCHEMA, 'Unknown ASE job schema')
    backend = spec.get('backend')
    require(isinstance(backend, dict) and backend.get('schema') == BACKEND and backend.get('engine') == 'ase',
            'Invalid ASE backend descriptor')
    potential, device = backend.get('potential'), backend.get('device')
    require(potential in ('emt','mace','chgnet'), 'Calculator not enabled')
    require(device in ('cpu','cuda') and (potential != 'emt' or device == 'cpu'), 'Unsupported calculator/device')
    if potential == 'mace':
        require(backend.get('model_file') == 'potentials/mace.model' and
                isinstance(backend.get('model_sha256'), str) and re.fullmatch(r'[0-9a-f]{64}', backend['model_sha256']),
                'Missing or invalid MACE model fingerprint')
        head = backend.get('head')
        require(head is None or (isinstance(head, str) and 0 < len(head) <= 100), 'Invalid MACE model head')
    if potential == 'chgnet':
        require(backend.get('model_name') in ('0.3.0','0.2.0','r2scan'), 'Unsupported CHGNet model')
        require(spec.get('boundary') == ['p','p','p'], 'CHGNet is limited to fully periodic cells pending mixed-boundary validation')
    require(type(spec.get('threads')) is int and 1 <= spec['threads'] <= 1024, 'Invalid CPU thread count')
    method = spec.get('method')
    require(isinstance(method, dict) and method.get('kind') in ('energy', 'minimize'), 'Only energy/minimization are enabled')
    if method['kind'] == 'minimize':
        require(method.get('algorithm') in ('BFGS','FIRE'), 'Unsupported optimizer')
        positive(method.get('fmax_eV_A'), 'Force tolerance')
        require(type(method.get('steps')) is int and 1 <= method['steps'] <= 100000, 'Invalid maximum optimizer steps')


def make_calculator(backend, root, threads):
    potential, device = backend['potential'], backend['device']
    provenance = {'potential': potential, 'ase_version': metadata.version('ase'), 'device': device}
    if potential == 'emt':
        from ase.calculators.emt import EMT
        return EMT(), provenance
    import torch
    require(device != 'cuda' or torch.cuda.is_available(), 'CUDA requested but unavailable; no fallback')
    torch.set_num_threads(threads)
    provenance['torch_version'] = str(torch.__version__)
    if potential == 'mace':
        from mace.calculators import MACECalculator
        model = root/backend['model_file']
        require(model.is_file(), 'Missing uploaded MACE checkpoint')
        fingerprint = sha256(model)
        require(fingerprint == backend['model_sha256'], 'MACE checkpoint fingerprint mismatch')
        # Trusted local model only; do not fetch remote checkpoints. MACE/torch
        # may deserialize Python objects. Never load a model from an unknown source.
        options = {'model_paths': [str(model)], 'device': device}
        if backend.get('head'):
            options['head'] = backend['head']
        calc = MACECalculator(**options)
        resolved_head = getattr(calc, 'head', None)
        if backend.get('head'):
            require(resolved_head == backend['head'] and resolved_head in calc.available_heads, 'Requested MACE model head was not selected')
        provenance.update(mace_version=metadata.version('mace-torch'), model_sha256=fingerprint,
                          model_filename=backend.get('original_model_name'),
                          head=None if resolved_head is None else str(resolved_head),
                          dtype=str(next(calc.models[0].parameters()).dtype))
        return calc, provenance
    from chgnet.model.model import CHGNet
    from chgnet.model.dynamics import CHGNetCalculator
    model = CHGNet.load(model_name=backend['model_name'], use_device=device)
    calc = CHGNetCalculator(model=model, use_device=device, on_isolated_atoms='error')
    # Bind the effective installed weights, not just a friendly model name.
    digest = hashlib.sha256()
    for name, tensor in sorted(model.state_dict().items()):
        t = tensor.detach().cpu().contiguous()
        digest.update(name.encode('utf-8')+b'\0')
        digest.update(str(t.dtype).encode('ascii')+b'\0')
        digest.update(str(tuple(t.shape)).encode('ascii')+b'\0')
        digest.update(t.reshape(-1).view(torch.uint8).numpy().tobytes())
    provenance.update(chgnet_version=metadata.version('chgnet'), model_name=backend['model_name'],
                      model_weights_sha256=digest.hexdigest())
    return calc, provenance


def setup(root, spec):
    single_driver()
    validate_spec(spec)
    os.environ['OMP_NUM_THREADS'] = str(spec['threads'])
    path = root/'configuration/structure.data'
    require(path.is_file(), 'Missing configuration/structure.data')
    atoms = load_structure(path, spec.get('type_mapping'), spec.get('boundary'), spec.get('frozen_atom_ids', []))
    calculator, provenance = make_calculator(spec['backend'], root, spec['threads'])
    return ASEAdapter(atoms, calculator), {**provenance, 'structure_sha256': sha256(path)}


def write_json(path, data):
    with Path(path).open('x', encoding='utf-8') as handle:
        json.dump(data, handle, indent=2, allow_nan=False)
        handle.write('\n')


def run(root, check=False):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write
    root = Path(root)
    spec = json.loads((root/'ase-job.json').read_text())
    adapter, provenance = setup(root, spec)
    energy, forces, stress = adapter.evaluate()
    print(json.dumps({'preflight': 'passed', 'backend': provenance, 'atom_count': len(adapter.atoms),
                      'initial_energy_eV': energy, 'stress_available': stress is not None}, allow_nan=False))
    if check:
        return 0
    out = root/'results'
    out.mkdir(exist_ok=False)
    initial = energy
    method = spec['method']
    relaxation = None
    if method['kind'] == 'minimize':
        relaxation = adapter.minimize(method['algorithm'], method['fmax_eV_A'], method['steps'], out/'optimizer.log')
        energy, forces, stress = adapter.evaluate()
    result = {'schema': 'simsforge.ase-result.v1', 'backend': provenance, 'method': method,
              'status': 'complete' if relaxation is None or relaxation['converged'] else 'not_converged',
              'atom_count': len(adapter.atoms), 'type_mapping': spec['type_mapping'], 'boundary': spec['boundary'],
              'frozen_atom_ids': spec.get('frozen_atom_ids', []),
              'initial_energy_eV': initial, 'final_energy_eV': energy,
              'energy_per_atom_eV': energy/len(adapter.atoms),
              'stress_eV_A3': None if stress is None else stress.tolist(),
              'stress_convention': 'ASE tensile-positive Cartesian tensor',
              'relaxation': relaxation, 'structure': 'final.extxyz', 'forces': 'forces.csv'}
    final = adapter.atoms.copy()
    properties = dict(energy=energy, forces=forces)
    if stress is not None:
        properties['stress'] = stress
    final.calc = SinglePointCalculator(final, **properties)
    write(out/'final.extxyz', final, format='extxyz')
    with (out/'forces.csv').open('x', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['atom_id','fx_eV_A','fy_eV_A','fz_eV_A'])
        for atom_id, force in zip(final.arrays['id'], forces):
            writer.writerow([int(atom_id), *map(float, force)])
    write_json(out/'summary.json', result)
    print(json.dumps(result, allow_nan=False))
    return 0 if result['status']=='complete' else 2


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check', action='store_true', help='Evaluate real input on the requested calculator without creating results')
    args=p.parse_args()
    try:
        return run(Path(__file__).resolve().parent, check=args.check)
    except Exception as exc:
        print('simsForge ASE: '+str(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
