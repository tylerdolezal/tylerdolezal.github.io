"""Build the cross-engine validation suite from the user's previous test archive."""
import argparse, hashlib, json, shutil, subprocess, zipfile
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, atomic_masses
from ase.io import read
from io import StringIO
from src.templates.ase_runtime import load_structure

def data_text(atoms, ids, types, mapping, box, origin=(0,0,0)):
    coords=atoms.positions+np.asarray(origin)
    lines=['simsForge integration fixture','',f'{len(atoms)} atoms',f'{len(mapping)} atom types','']
    lines.extend(f'{a:.16g} {a+v:.16g} {axis}lo {axis}hi' for a,v,axis in zip(origin,box,'xyz'))
    lines+=['','Masses','']
    lines.extend(f'{i} {atomic_masses[atomic_numbers[s]]:.10g} # {s}' for i,s in enumerate(mapping,1))
    lines+=['','Atoms # atomic','']
    lines.extend(f'{i} {t} '+' '.join(f'{v:.16g}' for v in x) for i,t,x in zip(ids,types,coords))
    return '\n'.join(lines)+'\n'

def make(archive,root):
    root.mkdir(parents=True,exist_ok=False)
    (root/'fixtures').mkdir()
    (root/'potentials').mkdir()
    z=zipfile.ZipFile(archive)
    model=z.read('potentials/mace.model')
    assert hashlib.sha256(model).hexdigest()=='2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5'
    (root/'potentials/mace.model').write_bytes(model)
    items=[]
    def add(id,atoms,ids,types,mapping,boundary,fixed,stage,catalog=None):
        file=root/'fixtures'/f'{id}.data'
        file.write_text(data_text(atoms,ids,types,mapping,atoms.cell.lengths()))
        audited=load_structure(file,mapping,boundary,fixed)
        np.testing.assert_allclose(audited.positions,atoms.positions,rtol=0,atol=1e-10)
        items.append({'id':id,'mapping':mapping,'boundary':boundary,'count':len(atoms),'fixed':fixed,'stage':stage,**({'catalog':catalog} if catalog else {})})
    for path in sorted(n for n in z.namelist() if n.startswith('fixtures/') and n.endswith('/meta.json')):
        case=path.split('/')[1];m=json.loads(z.read(path))
        raw=z.read(f'fixtures/{case}/structure.data')
        assert hashlib.sha256(raw).hexdigest()==m['structure_sha256']
        atoms=Atoms(numbers=m['numbers'],positions=m['positions'],cell=m['cell'],pbc=[x=='p' for x in m['boundary']])
        mapping=m['mapping']
        t=np.array([mapping.index(s)+1 for s in atoms.get_chemical_symbols()])
        ids=np.arange(1,len(atoms)+1)
        add(case+'-initial',atoms,ids,t,mapping,m['boundary'],m['fixed'],{'kind':'energy'})
        final=f'fixtures/{case}/ase-stage3-final.extxyz'
        if final in z.namelist():
            end=read(StringIO(z.read(final).decode()),format='extxyz')
            assert np.array_equal(end.arrays['id'],ids) and np.array_equal(end.arrays['type'],t)
            add(case+'-relaxed',end,ids,t,mapping,m['boundary'],m['fixed'],{'kind':'energy'})
        if case in ('cell','bulk_b','gb','slab_b','vacancy','edge','screw'):
            add(case+'-min',atoms,ids,t,mapping,m['boundary'],m['fixed'],{'kind':'minimization','ftol':0.07,'iterations':600})
    from ase.build import bulk
    atoms=bulk('Ni','fcc',a=3.52,cubic=True).repeat((2,2,2))
    ids=np.arange(1,len(atoms)+1);base=np.ones(len(atoms),dtype=int)
    b=['p']*3
    stage=dict(attempts=80,temperature_K=600,seed=421,snapshot_every=0,trace_format='scientific',observables_every=10,tokens=[])
    catalog={'schema':'simsforge.interstitial-sites.v1','frame':'gb-normal-y-depth-z','pbc':[True]*3,'bounds':{'lo':[0]*3,'hi':[7.04]*3},'host_atom_count':len(atoms),'host_id_max':len(atoms),
             'host_reference':[[int(i),*map(float,x)] for i,x in zip(ids,atoms.positions)],
             'sites':[{'id':'I1','position_A':[1.76,1.76,1.76],'occupancy':None},{'id':'I2','position_A':[5.28,5.28,5.28],'occupancy':None}]}
    mixed=atoms.copy();mixed.numbers[::2]=24
    mixed_types=base.copy();mixed_types[::2]=2
    add('mc-canonical',mixed,ids,mixed_types,['Ni','Cr'],b,[],{**stage,'kind':'canonical_swap','swap_types':[1,2]})
    add('mc-sgc',mixed,ids,mixed_types,['Ni','Cr'],b,[],{**stage,'kind':'sgc_transmute','active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0,'2':0}})
    add('mc-gc',atoms,ids,base,['Ni','B'],b,[],{**stage,'kind':'fixed_site_gcmc','interstitial_type':2,'mu_eV':-6.42,'gc_sampling':'static'},catalog)
    add('mc-hybrid',mixed,ids,mixed_types,['Ni','Cr','B'],b,[],{**stage,'kind':'hybrid_sgc_gcmc','active_types':[1,2],'reference_type':1,'delta_mu_eV':{'1':0,'2':0},
        'interstitial_type':3,'mu_eV':-6.42,'gc_sampling':'static','gc_move_fraction':.5},catalog)
    (root/'fixtures.json').write_text(json.dumps(items,indent=2)+'\n')
    subprocess.run(['node',str(Path(__file__).with_suffix('.cjs')),str(root)],check=True)
    # Reuse the exact generated package runtime. Keep model once, shared through
    # runtime-created relative symlink. Case-specific definitions remain independent.
    for engine in ('ase','lammps'):
        with zipfile.ZipFile(root/f'template-{engine}.zip') as package:
            for item in items:
                folder=root/'cases'/item['id']/engine
                for name in package.namelist():
                    n=name.removeprefix('export/')
                    if not n or n.endswith('/') or n.startswith(('configuration/','potentials/','sims_file/')) or n in ('config.json','ase-job.json'):continue
                    dest=folder/n;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(package.read(name))
        (root/f'template-{engine}.zip').unlink()
    (root/'cases.txt').write_text('\n'.join(i['id'] for i in items)+'\n')
    for f in Path(__file__).with_name('hpc-integration').iterdir():
        if f.is_file():shutil.copyfile(f,root/f.name)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('root',type=Path)
    a=p.parse_args();make(a.archive,a.root.resolve())
