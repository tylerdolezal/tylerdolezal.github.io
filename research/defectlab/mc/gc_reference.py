"""Collective fixed-volume trial relaxation and serial dilute bulk reservoir reference."""
import hashlib
import json
import os
import sys
import math
from pathlib import Path
import tempfile

import numpy as np

from .engine import KB_EV_K, LammpsState, require

DEFAULTS = dict(algorithm='cg', etol=0.0, ftol_eV_A=1e-2,
                max_iterations=10000, max_evaluations=100000)
PRESSURE_TOL_BAR = 100.0


def settings(raw=None):
    s = {**DEFAULTS, **(raw or {})}
    require(set(s) == set(DEFAULTS) and s['algorithm'] == 'cg', 'Only CG minimization is supported')
    for k in ('etol', 'ftol_eV_A'):
        require(type(s[k]) in (int, float) and math.isfinite(s[k]) and
                (0 <= s[k] <= 1 if k == 'etol' else 0 < s[k] <= 1), 'Invalid GC minimization tolerance')
    for k in ('max_iterations', 'max_evaluations'):
        require(type(s[k]) is int and 1 <= s[k] <= 10000000, 'Invalid GC minimization limit')
    return s


def minimize(state, raw, volume=False):
    s = settings(raw)
    lmp = state.lmp
    lmp.command('min_style cg')
    lmp.command('min_modify norm two')
    # The volume reference is zero-pressure isotropic relaxation, not a
    # variable-volume production proposal. Reinitializing CG can remove
    # residual box stress after the first box/minimizer coupling.
    for _ in range(3 if volume else 1):
        if volume:
            lmp.command('fix sf_gc_box all box/relax iso 0.0 vmax 0.001')
        try:
            lmp.command('minimize {etol} {ftol_eV_A} {max_iterations} {max_evaluations}'.format(**s))
        finally:
            if volume:
                lmp.command('unfix sf_gc_box')
        energy = state.score()
        n = int(lmp.extract_global('nlocal'))
        local_f = lmp.numpy.extract_atom('f')[:n, :3]
        force_sq = float(np.sum(local_f**2))
        force = math.sqrt(state.comm.allreduce(force_sq) if state.comm is not None else force_sq)
        pressure = float(lmp.get_thermo('press')) if volume else None
        if math.isfinite(force) and force <= s['ftol_eV_A'] * 1.01 and (
                not volume or math.isfinite(pressure) and abs(pressure) <= PRESSURE_TOL_BAR):
            if not volume:
                state.assert_box()
            lo, hi, _ = state.read_box()
            return dict(energy_eV=energy, force_norm_eV_A=force, pressure_bar=pressure,
                        volume_A3=float(np.prod(hi-lo)))
    raise RuntimeError(f'GC CG convergence not verified: force norm {force:.6g} eV/Å, pressure {pressure} bar')


# Orthogonal bulk conventional-cell basis and representative oct/tet seeds.
BASIS = {
    'FCC': ([(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)], (1,1,1),
            {'oct': ((.5,0,0),1), 'tet': ((.25,.25,.25),2)}),
    'BCC': ([(0,0,0),(.5,.5,.5)], (1,1,1),
            {'oct': ((.5,0,0),3), 'tet': ((0,.5,.25),6)}),
    'HCP': ([(0,0,0),(.5,.5,0),(.5,1/6,.5),(0,2/3,.5)], (1,math.sqrt(3),1),
            {'oct': ((0,1/3,.25),1), 'tet': ((.5,1/6,.125),2)})
}


def chemical_potential(e0, temperature, concentration, unit, multiplicity):
    require(math.isfinite(e0) and math.isfinite(temperature) and temperature>0, 'Invalid reservoir energy or temperature')
    require(unit in ('ppm', 'at%') and type(concentration) in (int,float)
            and math.isfinite(concentration) and concentration > 0, 'Invalid reservoir concentration')
    x = concentration / (1e6 if unit == 'ppm' else 100)
    require(0 < x < 1, 'Atomic concentration must be between zero and one')
    theta = x / (multiplicity * (1-x))
    require(0 < theta < 1, 'Requested concentration exceeds the selected interstitial sublattice')
    return e0 + KB_EV_K * temperature * (math.log(theta)-math.log1p(-theta)), theta, x


def bulk_geometry(ref):
    lattice = ref['lattice']
    require(lattice in BASIS, 'Unsupported pure-parent lattice')
    basis, shape, families = BASIS[lattice]
    require(ref['site_family'] in families, 'Unsupported bulk site family')
    a = float(ref['a_A'])
    require(math.isfinite(a) and 0.5 <= a <= 20, 'Invalid reference lattice parameter')
    cell = np.array(shape)*a
    if lattice == 'HCP':
        ratio = float(ref['c_over_a'])
        require(math.isfinite(ratio) and 1 <= ratio <= 3, 'Invalid HCP c/a ratio')
        cell[2] *= ratio
    # Choose an approximately cubic 4000-host-atom reference (at least four cells/axis).
    target_length=(4000*np.prod(cell)/len(basis))**(1/3)
    reps=np.maximum(4,np.rint(target_length/cell).astype(int))
    require(np.prod(reps)*len(basis) <= 100000, 'Bulk reference exceeds 100,000 atoms')
    positions = np.array([(np.array(i)+q)*cell for i in np.ndindex(*reps) for q in basis])
    seed, multiplicity = families[ref['site_family']]
    frac = (reps//2 + np.array(seed))/reps
    return positions, cell*reps, frac, multiplicity, reps


def source_masses(path):
    masses = {}
    reading = False
    for raw in Path(path).read_text().splitlines():
        line = raw.split('#')[0].strip()
        if line == 'Masses':
            reading = True
            continue
        if not reading or not line:
            continue
        fields = line.split()
        if not fields[0].isdigit():
            break
        require(len(fields) == 2, 'Invalid atomic mass record')
        masses[int(fields[0])] = float(fields[1])
    require(masses and set(masses) == set(range(1,len(masses)+1)) and
            all(math.isfinite(v) and v > 0 for v in masses.values()), 'Reference requires all declared type masses')
    return masses


POLICY = 'pure-parent-isotropic-cg-4000-v1'
GC_KINDS = {'fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc'}


def digest(value):
    # JSON browser round trips turn integral floats into ints; canonicalize them.
    def normalized(v):
        if isinstance(v,dict):return {k:normalized(x) for k,x in v.items()}
        if isinstance(v,list):return [normalized(x) for x in v]
        if type(v) is float and math.isfinite(v) and v.is_integer():return int(v)
        return v
    return hashlib.sha256(json.dumps(normalized(value),sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def identity(stage,design,root):
    """Temperature, concentration, replica seed and production geometry are NOT reservoir-energy inputs."""
    ref=stage['bulk_reference']
    minim=settings(stage.get('gc_minimization'))
    mapping=design['potential']['manual']['atom_type_mapping']
    host,solute=ref['parent_type'],stage['interstitial_type']
    require(isinstance(mapping,list) and 1<=host<=len(mapping) and 1<=solute<=len(mapping)
            and host!=solute and mapping[host-1]==ref['parent_element'] and mapping[solute-1]==ref['interstitial_element'],
            'Bulk reference mapping differs from design')
    meta=json.loads((root/'configuration/metadata.json').read_text())
    require(meta.get('parent_element')==ref['parent_element'] and meta.get('parent')==ref['lattice']
            and meta.get('lattice_parameter')==ref['a_A'],'Bulk reference differs from structure metadata')
    if ref['lattice']=='HCP':
        require(meta.get('c_over_a',meta.get('ratio'))==ref['c_over_a'],'HCP ratio differs from metadata')
    xyz,dims,fraction,m,reps=bulk_geometry(ref)
    chemical_potential(0,stage['temperature_K'],ref['concentration'],ref['unit'],m)
    masses=source_masses(root/'configuration/structure.data')
    require(set(masses)==set(range(1,len(mapping)+1)),'Reference requires mass for each type')
    files=[root/'sims_file/potential.mod',*sorted((root/'potentials').iterdir())]
    potential={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}
    key={k:v for k,v in ref.items() if k not in ('concentration','unit')}
    return dict(policy=POLICY,reference=key,interstitial_type=solute,atom_type_mapping=mapping,
                masses={str(k):v for k,v in masses.items()},repeats=reps.tolist(),host_atoms=len(xyz),
                site_multiplicity=m,minimization=minim,pressure_tolerance_bar=PRESSURE_TOL_BAR,
                potential_sha256=potential)


def resolve(factory,stage,design,root=Path('.')):
    ident=identity(stage,design,root)
    ref=stage['bulk_reference']; minim=ident['minimization']
    host,solute=ref['parent_type'],stage['interstitial_type']
    xyz,dims,fraction,m,reps=bulk_geometry(ref)
    masses={int(k):v for k,v in ident['masses'].items()}
    with tempfile.TemporaryDirectory(prefix='sf_gc_',dir=root) as tmp:
        data = Path(tmp)/'bulk.data'
        with data.open('w') as f:
            f.write(f'SimsForge pure-parent reservoir\n\n{len(xyz)} atoms\n{len(masses)} atom types\n\n')
            for axis, dim in zip('xyz',dims):
                f.write(f'0 {dim:.16g} {axis}lo {axis}hi\n')
            f.write('\nMasses\n\n')
            for t,mass in sorted(masses.items()):
                f.write(f'{t} {mass:.16g}\n')
            f.write('\nAtoms # atomic\n\n')
            for i,q in enumerate(xyz,1):
                f.write(f'{i} {host} '+' '.join(f'{v:.16g}' for v in q)+'\n')
        lmp = factory(cmdargs=['-screen','none','-log','none'])
        try:
            for cmd in ['units metal','atom_style atomic','boundary p p p','atom_modify map array',
                        f'read_data {data}', 'thermo_style custom step pe press fnorm', 'thermo 1000']:
                lmp.command(cmd)
            lmp.file(str(root/'sims_file/potential.mod'))
            state = LammpsState(lmp)
            bulk = minimize(state,minim,volume=True)
            lo,hi,_ = state.read_box()
            site = lo + fraction*(hi-lo)
            state.insert(len(xyz)+1,solute,site)
            inserted = minimize(state,minim,volume=True)
            lo,hi,_ = state.read_box()
            # Record departure from the chosen seed. Large displacement is a
            # warning, not an assertion of which basin is occupied.
            actual = np.array(state.read_atom(len(xyz)+1)['x'])
            displacement = (actual-lo)/(hi-lo)-fraction
            displacement -= np.rint(displacement)
            drift = float(np.linalg.norm(displacement*(hi-lo)))
            version = lmp.version()
        finally:
            lmp.close()
    e0=inserted['energy_eV']-bulk['energy_eV']
    evidence={**ident['reference'],'schema':'simsforge.gc-bulk-reference.v1',
              'model':'dilute-independent-site-minimized-energy','identity':ident,'reference_id':digest(ident),
              'host_atoms':len(xyz),'repeats':reps.tolist(),'site_multiplicity':m,'E0_eV':e0,
              'bulk':bulk,'inserted':inserted,'site_seed_displacement_A':drift,
              'site_seed_warning':drift>.15*ref['a_A'],'minimization':minim,
              'pressure_tolerance_bar':PRESSURE_TOL_BAR,'lammps_version':version,
              'potential_sha256':ident['potential_sha256']}
    evidence['evidence_sha256']=digest(evidence)
    return evidence


def verify_evidence(evidence,ident):
    require(isinstance(evidence,dict) and evidence.get('schema')=='simsforge.gc-bulk-reference.v1'
            and evidence.get('identity')==ident and evidence.get('reference_id')==digest(ident),
            'Bulk reference identity mismatch')
    require(evidence.get('evidence_sha256')==digest({k:v for k,v in evidence.items() if k!='evidence_sha256'}),
            'Bulk reference evidence checksum mismatch')
    require(not evidence.get('site_seed_warning') and math.isfinite(evidence['site_seed_displacement_A'])
            and 0<=evidence['site_seed_displacement_A']<=.15*ident['reference']['a_A'],
            'Bulk insertion departed substantially from selected site')
    require(all(evidence.get(k)==ident[k] for k in ('host_atoms','repeats','site_multiplicity','minimization','pressure_tolerance_bar','potential_sha256'))
            and all(evidence.get(k)==v for k,v in ident['reference'].items()),'Bulk reference metadata mismatch')
    require(type(evidence.get('lammps_version')) is int and evidence['lammps_version']>0,'Missing LAMMPS version')
    for k in ('bulk','inserted'):
        v=evidence[k]
        require(all(math.isfinite(v[x]) for x in ('energy_eV','force_norm_eV_A','pressure_bar','volume_A3'))
                and 0<=v['force_norm_eV_A']<=ident['minimization']['ftol_eV_A']*1.01
                and abs(v['pressure_bar'])<=PRESSURE_TOL_BAR and v['volume_A3']>0,'Unconverged bulk reference')
    require(math.isfinite(evidence['E0_eV']) and evidence['E0_eV']==evidence['inserted']['energy_eV']-evidence['bulk']['energy_eV'],
            'Reference insertion energy mismatch')
    return evidence


def condition_report(evidence,stage):
    ref=stage['bulk_reference']
    mu,theta,x=chemical_potential(evidence['E0_eV'],stage['temperature_K'],ref['concentration'],ref['unit'],evidence['site_multiplicity'])
    # Keep checksum-scoped evidence separate from condition-specific values.
    return {**evidence,'temperature_K':stage['temperature_K'],'concentration':ref['concentration'],'unit':ref['unit'],
            'mu_eV':mu,'site_fraction':theta,'atomic_fraction':x}


def write_atomic(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as f:
        tmp=Path(f.name)
        try:
            json.dump(value,f,indent=2,allow_nan=False); f.write('\n'); f.flush(); os.fsync(f.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True); raise
    tmp.replace(path)


def prepared_evidence(root,stage,design):
    ident=identity(stage,design,root)
    path=root/'configuration'/'gc-references'/(digest(ident)+'.json')
    require(path.is_file(),'Shared GC reference missing. Run preparation first (bash submit.sh on HPC).')
    return verify_evidence(json.loads(path.read_text()),ident)


def ensure_prepared(root,allow_create=True,factory=None):
    """Called by serial orchestration only; array tasks never compute references independently."""
    root=Path(root).resolve()
    plan=json.loads((root/'sims_file'/'mc_plan.json').read_text())
    stages=[s for s in plan['stages'] if s.get('bulk_reference')]
    if not stages:return
    config=json.loads((root/'config.json').read_text()); design=config['design']
    for stage in stages:
        ident=identity(stage,design,root); key=digest(ident)
        path=root/'configuration'/'gc-references'/(key+'.json')
        if path.exists():
            prepared_evidence(root,stage,design);continue
        require(allow_create,'Shared GC reference missing. Submit using bash submit.sh.')
        lock=path.with_suffix('.lock');lock.parent.mkdir(parents=True,exist_ok=True)
        lock.mkdir()
        try:
            if path.exists(): prepared_evidence(root,stage,design);continue
            if factory is None:
                from lammps import lammps
                factory=lammps
            evidence=None
            candidates=root/'configuration'/'gc-reference-candidates.json'
            if candidates.exists():
                # Reuse only an exact, checksummed, converged reference from the same LAMMPS build date.
                lmp=factory(cmdargs=['-screen','none','-log','none'])
                try: version=lmp.version()
                finally: lmp.close()
                for item in json.loads(candidates.read_text()):
                    try:
                        if item.get('lammps_version')!=version:continue
                        evidence=verify_evidence(item,ident);break
                    except (RuntimeError,ValueError,TypeError,KeyError):continue
            if evidence is None:
                cwd=Path.cwd()
                try:
                    os.chdir(root)
                    evidence=resolve(factory,stage,design,root)
                finally: os.chdir(cwd)
                # Retain failed site evidence for review, but do not publish a usable reference.
                write_atomic(root/'results'/'preparation'/('gc-'+key+'.json'),evidence)
                verify_evidence(evidence,ident)
            write_atomic(root/'results'/'preparation'/('gc-'+key+'.json'),evidence)
            write_atomic(path,evidence)
            print('Prepared shared GC reference '+key+'; E0='+str(evidence['E0_eV'])+' eV',flush=True)
        finally:lock.rmdir()


if __name__=='__main__':
    try:
        if any(int(os.environ.get(k,'1'))>1 for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE') if os.environ.get(k,'1').isdigit()):
            raise RuntimeError('GC reference preparation must be launched once, not under production MPI.')
        ensure_prepared(Path.cwd())
    except Exception as error:
        print('GC reference preparation failed: '+str(error),file=sys.stderr)
        sys.exit(1)
