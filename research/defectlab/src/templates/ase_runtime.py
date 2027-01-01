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
import tempfile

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
    from ase.neighborlist import neighbor_list
    distances=neighbor_list('d',atoms,0.5)
    require(len(distances)==0,'Overlapping atoms or periodic images within 0.5 Å')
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
    require(isinstance(backend, dict) and backend.get('schema') == BACKEND and backend.get('engine') in ('ase','lammps'),
            'Invalid ASE backend descriptor')
    potential, device = backend.get('potential'), backend.get('device')
    require(potential in ('emt','mace','chgnet') and (backend['engine']=='ase' or potential=='mace'), 'Calculator not enabled')
    require(device in ('cpu','cuda') and (potential != 'emt' or device == 'cpu') and (backend['engine']=='ase' or device=='cpu'), 'Unsupported calculator/device')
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
    require(isinstance(method, dict) and method.get('kind') in ('energy', 'minimize','mc','workflow'), 'Unknown MLIP method')
    if method['kind']=='workflow':
        from mlip_workflow import validate_method
        validate_method(spec)
    if method['kind']=='mc':
        stage=method.get('stage')
        require(device=='cpu' and spec.get('boundary')==['p']*3
                and not spec.get('frozen_atom_ids'), 'Static MC requires a fully periodic CPU cell without frozen groups')
        require(isinstance(stage,dict) and stage.get('id')=='001'
                and stage.get('kind') in ('canonical_swap','sgc_transmute','fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc')
                and stage.get('gc_sampling','static')=='static'
                and not any(stage.get(k) for k in ('site_canonical','bulk_reference','gc_minimization','composition_initialization','checkpoint_end','csro')),
                'Unsupported static MC stage')
        require(stage.get('kind') not in ('fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc') or stage.get('site_manifest')=='sims_file/mc_sites.json','Invalid fixed-site manifest')
        require(type(stage.get('attempts')) is int and 1<=stage['attempts']<=2000000,'Invalid MC attempts')
    if method['kind'] == 'minimize':
        require(method.get('algorithm') in (('CG','FIRE') if backend['engine']=='lammps' else ('BFGS','FIRE')), 'Unsupported optimizer')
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
        model = root/backend['model_file']
        require(model.is_file(), 'Missing uploaded MACE checkpoint')
        fingerprint = sha256(model)
        require(fingerprint == backend['model_sha256'], 'MACE checkpoint fingerprint mismatch')
        # Trusted local model only; do not fetch remote checkpoints. MACE/torch
        # may deserialize Python objects. Never load a model from an unknown source.
        # The source file was explicitly selected as trusted and hashed. PyTorch 2.6+
        # defaults to weights_only; legacy MACE model objects need ordinary loading.
        os.environ.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1')
        from mace.calculators import MACECalculator
        options = {'model_paths': [str(model)], 'device': device}
        if backend.get('head'):
            options['head'] = backend['head']
        calc = MACECalculator(**options)
        resolved_head = getattr(calc, 'head', None)
        require(len(getattr(calc,'available_heads',[]) or [])<=1 or backend.get('head'),'Multi-head checkpoint: explicitly select one model head')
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
    backend=spec['backend']
    if backend['engine']=='lammps':
        from native_mace import NativeMACE
        converted=root/'potentials/converted/mace.model-lammps.pt'
        receipt=json.loads((converted.parent/'model.json').read_text())
        require(receipt['source_sha256']==backend['model_sha256']==sha256(root/backend['model_file'])
                and receipt['requested_head']==backend.get('head') and receipt['converted_sha256']==sha256(converted)
                and receipt['torch_version']==metadata.version('torch') and receipt['mace_version']==metadata.version('mace-torch'),
                'Converted model does not match current source, head, or runtime')
        provenance=dict(receipt,engine='lammps',potential='mace',device='cpu',structure_sha256=sha256(path))
        return NativeMACE(atoms,root,spec,converted,provenance,require),provenance
    calculator, provenance = make_calculator(backend, root, spec['threads'])
    provenance['engine']='ase'
    return ASEAdapter(atoms, calculator), {**provenance, 'structure_sha256': sha256(path)}


def write_json(path, data):
    def convert(value):
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return value.tolist()
        raise TypeError(f'Unsupported JSON value: {type(value).__name__}')
    path = Path(path)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                         prefix='.'+path.name+'.', delete=False) as handle:
            temporary = Path(handle.name)
            json.dump(data, handle, indent=2, allow_nan=False, default=convert)
            handle.write('\n')
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def run(root, check=False):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write
    root = Path(root).resolve()
    spec = json.loads((root/'ase-job.json').read_text())
    adapter, provenance = setup(root, spec)
    try:
        return run_adapter(root,spec,adapter,provenance,check)
    finally:
        if hasattr(adapter,'close'): adapter.close()

def source_masses(source, mapping):
    masses={}
    active=False
    for raw in Path(source).read_text().splitlines():
        line=raw.split('#')[0].strip()
        if line=='Masses':
            active=True
            continue
        if not active or not line:continue
        fields=line.split()
        if not fields[0].isdigit():break
        require(len(fields)==2,'Invalid source mass')
        masses[int(fields[0])]=float(fields[1])
    require(set(masses)==set(range(1,len(mapping)+1)) and all(math.isfinite(v) and v>0 for v in masses.values()),'Missing source type masses')
    return masses

def write_final_data(path,atoms,spec,source):
    # Preserve declared numeric types, including unoccupied species.
    mapping=spec['type_mapping']
    masses=source_masses(source,mapping)
    lo=np.asarray(atoms.info['simsforge_origin_A'])
    hi=lo+atoms.cell.lengths()
    xyz=atoms.get_positions(wrap=True)+lo
    with Path(path).open('x') as f:
        f.write(f'simsForge final atomic configuration\n\n{len(atoms)} atoms\n{len(mapping)} atom types\n\n')
        for axis,a,b in zip('xyz',lo,hi):f.write(f'{a:.16g} {b:.16g} {axis}lo {axis}hi\n')
        f.write('\nMasses\n\n')
        for i,element in enumerate(mapping,1):f.write(f'{i} {masses[i]:.16g} # {element}\n')
        f.write('\nAtoms # atomic\n\n')
        order=np.argsort(atoms.arrays['id'])
        for i,t,x in zip(atoms.arrays['id'][order],atoms.arrays['type'][order],xyz[order]):f.write(f'{i} {t} '+' '.join(f'{v:.16g}' for v in x)+'\n')


def run_mc(root,spec,adapter,provenance,check):
    from mc.ase_state import ASEState
    from mc.engine import run_state_stage, LammpsState
    stage=dict(spec['method']['stage'])
    mapping=spec['type_mapping']
    source=root/'configuration/structure.data'
    masses=source_masses(source,mapping)
    native=spec['backend']['engine']=='lammps'
    state=LammpsState(adapter.lmp) if native else ASEState(adapter.atoms,mapping,[masses[i] for i in range(1,len(mapping)+1)])
    prior=Path.cwd()
    os.chdir(root)
    try:
        if check:
            # Exercise the actual state mutation/rollback and evaluator, not
            # only a run-zero. No production outputs are retained by preflight.
            with tempfile.TemporaryDirectory(prefix='.simsforge-mc-check-',dir=root) as temp:
                probe={**stage,'attempts':min(4,stage['attempts']),'snapshot_every':0,
                       'observables_every':0,'trace_format':'scientific','validation_mode':True}
                summary=run_state_stage(state,probe,Path(temp)/'probe')
                print(json.dumps({'preflight':'passed','mc_attempts':summary['attempts'],'backend':provenance}))
            return 0
        out=root/'results'
        out.mkdir(exist_ok=False)
        stage['final_structure_only']=True
        stage['trace_format']=stage.get('trace_format','scientific')
        dest=out/'mc_001'
        config_path=root/'config.json'
        config=json.loads(config_path.read_text()) if config_path.is_file() else {}
        meta_path=root/'configuration/metadata.json'
        geometry=json.loads(meta_path.read_text()) if meta_path.is_file() else {}
        write_json(out/'metadata.json',{'schema':'simsforge.results.v1','design':config.get('design',{}),
                   'configuration':geometry,'replicas':1,
                   'energy_model':{'pair_style':spec['backend']['potential'],'backend':provenance}})
        summary=run_state_stage(state,stage,dest)
        summary['calculator_provenance']=provenance
        write_json(dest/'summary.json',summary)
        if native:
            from ase import Atoms
            ids,types,xyz=state.arrays()
            lo,hi,pbc=state.read_box()
            final=Atoms([mapping[t-1] for t in types],positions=xyz-lo,cell=hi-lo,pbc=pbc)
            final.set_array('id',ids)
            final.set_array('type',types)
            final.info['simsforge_origin_A']=lo.tolist()
        else:
            final=adapter.atoms
        write_final_data(out/'final.data',final,spec,source)
        print(json.dumps({'status':'complete','kind':stage['kind'],'attempts':summary['attempts'],
                          'final_energy_eV':summary['final_energy_eV']}))
        return 0
    finally:
        os.chdir(prior)

def run_adapter(root,spec,adapter,provenance,check):
    from ase.calculators.singlepoint import SinglePointCalculator
    from ase.io import write
    energy, forces, stress = adapter.evaluate()
    print(json.dumps({'preflight': 'passed', 'backend': provenance, 'atom_count': len(adapter.atoms),
                      'initial_energy_eV': energy, 'stress_available': stress is not None}, allow_nan=False))
    if spec['method']['kind']=='workflow':
        from mlip_workflow import run_workflow
        return run_workflow(root,spec,adapter,provenance,check,{'load_structure':load_structure,'source_masses':source_masses,'write_json':write_json,'write_final_data':write_final_data})
    if spec['method']['kind']=='mc':
        return run_mc(root,spec,adapter,provenance,check)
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
    write_final_data(out/'final.data',final,spec,root/'configuration/structure.data')
    mobile=np.ones(len(final),dtype=bool)
    mobile[np.isin(final.arrays['id'],spec.get('frozen_atom_ids',[]))]=False
    result.update(force_norm_eV_A=float(np.linalg.norm(forces[mobile])),
                  max_force_eV_A=float(np.linalg.norm(forces[mobile],axis=1).max()),
                  volume_A3=float(final.get_volume()),box_lengths_A=final.cell.lengths().tolist(),
                  pressure_bar=None if stress is None else float(-np.trace(stress)/3*1602176.6208),
                  final_data='final.data')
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
    p.add_argument('--convert', action='store_true', help='Convert the trusted native MACE model for LAMMPS')
    p.add_argument('--check', action='store_true', help='Evaluate real input on the requested calculator without creating results')
    args=p.parse_args()
    try:
        root=Path(__file__).resolve().parent
        if args.convert:
            from native_mace import convert
            spec=json.loads((root/'ase-job.json').read_text())
            validate_spec(spec)
            require(spec['backend']['engine']=='lammps','Conversion only applies to native MACE')
            convert(root,spec['backend'],sha256,write_json,require)
            return 0
        return run(root, check=args.check)
    except Exception as exc:
        print('simsForge ASE: '+str(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
