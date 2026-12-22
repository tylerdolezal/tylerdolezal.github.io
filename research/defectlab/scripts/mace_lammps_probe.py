"""Developer-only MACE/LAMMPS run-0 validation deck.

Requires a deliberately prepared LAMMPS build and trusted *converted* model.
Does not auto-build LAMMPS, run MPI/MD/MC, or enable either native MACE route
in the production compiler. Compare with the same source model through ASE.
"""
import argparse
import csv
import math
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys


def input_deck(interface, elements, boundary):
    if interface not in ('original', 'mliap'):
        raise ValueError('Choose original MACE or unified ML-IAP')
    if not elements or any(not re.fullmatch(r'[A-Z][a-z]?', x) for x in elements):
        raise ValueError('Explicit element mapping required for every declared atom type')
    if len(boundary) != 3 or any(x not in ('p','f') for x in boundary):
        raise ValueError('Use fixed or periodic boundaries')
    common = ['units metal','dimension 3','atom_style atomic','atom_modify map yes',
              'newton on','boundary '+' '.join(boundary),'read_data structure.data']
    if interface == 'original':
        pair=['pair_style mace no_domain_decomposition',
              'pair_coeff * * model.pt '+' '.join(elements)]
    else:
        pair=['pair_style mliap unified model.pt 0',
              'pair_coeff * * '+' '.join(elements)]
    return '\n'.join(common+pair+['thermo_style custom step atoms pe pxx pyy pzz pxy pxz pyz',
        'thermo_modify norm no','run 0','print "SIMSFORGE_MACE_ENERGY_EV $(pe:%.17g)"',
        'write_dump all custom forces.dump id type x y z fx fy fz modify sort id format float %.17g'])+'\n'


def command(executable, interface, device):
    if interface == 'mliap' and device != 'cuda':
        raise ValueError('Unified ML-IAP validation requires a prepared Kokkos CUDA build')
    extra = ['-k','on','g','1','-sf','kk','-pk','kokkos','newton','on','neigh','half'] if interface=='mliap' else (['-k','on','g','1','-sf','kk'] if device=='cuda' else [])
    return [executable, *extra, '-in','probe.in','-log','probe.log']


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda:handle.read(1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()


def compare_with_ase(native, native_output, ase_output, energy_tol, force_tol):
    """Compare the same physical state, not different potentials or relaxed states."""
    if not all(math.isfinite(x) and x > 0 for x in (energy_tol,force_tol)):
        raise ValueError('Specify positive finite energy-per-atom and force tolerances')
    ase=json.loads((ase_output/'summary.json').read_text())
    if (ase.get('schema')!='simsforge.ase-result.v1' or ase.get('status')!='complete' or
            ase.get('method',{}).get('kind')!='energy' or ase.get('backend',{}).get('potential')!='mace' or
            ase['backend'].get('structure_sha256')!=native['structure_sha256'] or
            ase.get('type_mapping')!=native['elements'] or ase.get('boundary')!=native['boundary']):
        raise ValueError('Require an ASE MACE single-point result on the identical structure.data bytes')
    with (ase_output/'forces.csv').open() as handle:
        rows=list(csv.DictReader(handle))
    af={int(row['atom_id']):tuple(float(row[k]) for k in ('fx_eV_A','fy_eV_A','fz_eV_A')) for row in rows}
    lines=(native_output/'forces.dump').read_text().splitlines()
    header=[i for i,line in enumerate(lines) if line.startswith('ITEM: ATOMS ')]
    if len(header)!=1:
        raise ValueError('Expected a single native force snapshot')
    i=header[0];cols=lines[i].split()[2:]
    native_rows=[line.split() for line in lines[i+1:] if line.strip()]
    nf={int(row[cols.index('id')]):tuple(float(row[cols.index(k)]) for k in ('fx','fy','fz')) for row in native_rows}
    if not af or set(af)!=set(nf) or len(af)!=len(rows) or len(nf)!=len(native_rows) or len(af)!=ase['atom_count']:
        raise ValueError('Atom IDs or counts differ between ASE and LAMMPS')
    if not all(math.isfinite(v) for f in (*af.values(),*nf.values()) for v in f):
        raise ValueError('Nonfinite force data')
    de=abs(float(native['energy_eV'])-float(ase['final_energy_eV']))/len(af)
    df=max(math.dist(af[k],nf[k]) for k in af)
    if not math.isfinite(de):
        raise ValueError('Nonfinite energy difference')
    return {'passed':de<=energy_tol and df<=force_tol,'atom_count':len(af),
            'energy_difference_eV_per_atom':de,'max_force_vector_difference_eV_A':df,
            'energy_tolerance_eV_per_atom':energy_tol,'force_tolerance_eV_A':force_tol,
            'ase_model_sha256':ase['backend'].get('model_sha256'),
            'note':'Confirm the converted native artifact came from the same ASE model and head.'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--interface',choices=['original','mliap'],required=True)
    p.add_argument('--device',choices=['cpu','cuda'],required=True)
    p.add_argument('--lmp',default='lmp',help='Executable from your prepared MACE-enabled LAMMPS build')
    p.add_argument('--data',type=Path,required=True)
    p.add_argument('--model',type=Path,required=True,help='Trusted model converted for the selected interface')
    p.add_argument('--elements',nargs='+',required=True)
    p.add_argument('--boundary',nargs=3,default=['p','p','p'])
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--ase-results',type=Path,help='Optional identical-state ASE MACE single-point results')
    p.add_argument('--energy-tol-per-atom',type=float)
    p.add_argument('--force-tol',type=float)
    args=p.parse_args()
    try:
        m=re.search(r'^\s*(\d+)\s+atom types\s*(?:#.*)?$',args.data.read_text(),re.M)
        if not m or int(m[1])!=len(args.elements):
            raise ValueError('Map every declared atom type, including currently empty types')
        if args.ase_results and (args.prepare_only or args.energy_tol_per_atom is None or args.force_tol is None):
            raise ValueError('Comparison requires execution and explicit numerical tolerances')
        deck=input_deck(args.interface,args.elements,args.boundary)
        invoke=command(args.lmp,args.interface,args.device)
        if not args.model.is_file() or not args.model.stat().st_size:
            raise ValueError('Missing converted model')
        args.output.mkdir(parents=True,exist_ok=False)
        shutil.copyfile(args.data,args.output/'structure.data')
        shutil.copyfile(args.model,args.output/'model.pt')
        (args.output/'probe.in').write_text(deck)
        meta={'schema':'simsforge.mace-lammps-probe.v1','interface':args.interface,'device':args.device,
              'elements':args.elements,'boundary':args.boundary,'command':invoke,
              'structure_sha256':sha(args.output/'structure.data'),'converted_model_sha256':sha(args.output/'model.pt'),
              'status':'prepared'}
        if not args.prepare_only:
            # No shell and no MPI launch; specialized pair style must work on the real structure.
            result=subprocess.run(invoke,cwd=args.output,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            (args.output/'console.log').write_text(result.stdout)
            match=re.search(r'^SIMSFORGE_MACE_ENERGY_EV\s+([-+0-9.eE]+)\s*$',result.stdout,re.M)
            if result.returncode or not match or not (args.output/'forces.dump').is_file():
                meta['status']='failed'
            else:
                energy=float(match[1])
                if math.isfinite(energy):
                    meta.update(status='complete',energy_eV=energy)
                else:
                    meta['status']='failed'
        if args.ase_results and meta['status']=='complete':
            meta['comparison']=compare_with_ase(meta,args.output,args.ase_results,args.energy_tol_per_atom,args.force_tol)
            if not meta['comparison']['passed']:
                meta['status']='comparison_failed'
        (args.output/'summary.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
        print(json.dumps(meta,indent=2,allow_nan=False))
        return 1 if meta['status'] in ('failed','comparison_failed') else 0
    except Exception as e:
        print('MACE native probe: '+str(e),file=sys.stderr)
        return 1


if __name__=='__main__':
    raise SystemExit(main())
