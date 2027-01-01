"""Generate standalone, validation-only CPU workflows from passed MIT archive."""
import argparse, hashlib, json, shutil, zipfile
from pathlib import Path
from io import StringIO
import numpy as np
from ase.io import read
from ase.geometry import find_mic
from src.templates.ase_runtime import load_structure, write_final_data

SHA='2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5'
HERE=Path(__file__).resolve().parent
REPO=HERE.parent

def build(archive,root):
    root.mkdir(parents=True,exist_ok=False)
    z=zipfile.ZipFile(archive)
    run=next(n.rsplit('/',1)[0]+'/' for n in z.namelist() if n.startswith('runs/') and n.endswith('/summary.json') and '/cases/' not in n)
    assert json.loads(z.read(run+'summary.json'))['passed_count']==35
    model=z.read(run+'potentials/mace.model')
    assert hashlib.sha256(model).hexdigest()==SHA
    (root/'potentials').mkdir();(root/'potentials/mace.model').write_bytes(model)
    cases=[]
    def input_case(src,engine='ase',final=False):
        base=run+f'cases/{src}/{engine}/'
        spec=json.loads(z.read(base+'ase-job.json'))
        raw=z.read(base+('results/final.data' if final else 'configuration/structure.data'))
        return spec,raw
    def stage_md(kind,steps=120,seed=20270101,**kw):
        return dict(kind=kind,steps=steps,dt_fs=.5,temperature_K=300.,tdamp_fs=50.,sample_every=10,seed=seed,**kw)
    def add(name,src,stages,source_engine='ase',final=False,potential='mace',endpoint=None):
        spec,raw=input_case(src,source_engine,final)
        engines=['ase','lammps'] if potential=='mace' else ['ase']
        entry=dict(id=name,engines=engines,potential=potential,stages=stages,structure_sha256=hashlib.sha256(raw).hexdigest())
        for e in engines:
            p=root/'cases'/name/e;p.mkdir(parents=True)
            (p/'configuration').mkdir();data=p/'configuration/structure.data';data.write_bytes(raw)
            atoms=load_structure(data,spec['type_mapping'],spec['boundary'],spec.get('frozen_atom_ids',[]))
            entry['count']=len(atoms)
            backend={**spec['backend'],'engine':e} if potential=='mace' else dict(schema='simsforge.backend.v1',engine='ase',potential='chgnet',device='cpu',model_name='0.3.0')
            sp={**spec,'backend':backend,'method':dict(kind='workflow',validation_only=True,stages=stages)}
            (p/'ase-job.json').write_text(json.dumps(sp,indent=2)+'\n')
            if endpoint is not None:
                end=atoms.copy();end.positions[endpoint[0]]=endpoint[1]
                write_final_data(p/'configuration/endpoint.data',end,sp,data)
                load_structure(p/'configuration/endpoint.data',sp['type_mapping'],sp['boundary'])
            for srcfile,dst in [('ase_runtime.py','execute.py'),('mlip_workflow.py','mlip_workflow.py'),('mlip-environment.sh','mlip-environment.sh'),('mlip-python-setup.sh','mlip-python-setup.sh')]+([('native_mace.py','native_mace.py'),('native-mpi-runtime.sh','native-mpi-runtime.sh'),('build-mace.sh','build-mace.sh')] if e=='lammps' else []):
                shutil.copyfile(REPO/'src/templates'/srcfile,p/dst)
            (p/'mc').mkdir()
            for f in ('__init__.py','engine.py','ase_state.py','retention.py','site_canonical.py','gc_reference.py','csro.py','csro_pairs.py'):
                shutil.copyfile(REPO/'mc'/f,p/'mc'/f)
            # Same generated environment and execution path as standard jobs;
            # only the schema method is deliberately validation-only.
            for mode,phase in [('preflight','prepare'),('run','production')]:
                lines=['#!/bin/bash','set -eo pipefail','cd "$(dirname "$0")"','source ./mlip-environment.sh','export SF_THREADS=1',f'sf_mlip_environment {e} {potential} {phase}']
                if e=='lammps' and mode=='preflight':lines+=['python3 execute.py --convert']
                cmd=('"${MACE_MPI_LAUNCHER:?MPI launcher not configured}" -np 1 ' if e=='lammps' else '')+'python3 execute.py'
                lines+=[cmd+(' --check' if mode=='preflight' else '')]
                (p/f'{mode}.sh').write_text('\n'.join(lines)+'\n')
        cases.append(entry)
    minim=dict(kind='minimize',algorithm='FIRE',fmax_eV_A=.005,steps=1200)
    add('01-gb-tight-from-ase','gb-min',[minim],final=True)
    add('02-gb-tight-from-lammps','gb-min',[minim],source_engine='lammps',final=True)
    add('03-bulk-nve','cell-initial',[stage_md('nve',steps=160)])
    add('04-bulk-nvt','cell-initial',[stage_md('nvt',steps=160)])
    add('05-bulk-npt','cell-initial',[stage_md('npt',steps=200,pressure_bar=0.,pdamp_fs=150.)])
    add('06-slab-nvt','slab_b-relaxed',[stage_md('nvt',steps=100)])
    add('07-screw-frozen-nvt','screw-relaxed',[stage_md('nvt',steps=60)])
    add('08-tensile-strain','cell-initial',[stage_md('strain',steps=40,axis=0,strain_increment=.005,increments=5)])
    add('09-serial-min-npt-nvt','cell-initial',[dict(kind='minimize',algorithm='FIRE',fmax_eV_A=.03,steps=500),stage_md('npt',steps=120,pressure_bar=0.,pdamp_fs=150.),stage_md('nvt',steps=100)])
    for n,src in [('10-canonical-md-mc-md','mc-canonical'),('11-sgc-md-mc-md','mc-sgc')]:
        spec,_=input_case(src)
        mc={**spec['method']['stage'],'attempts':40,'observables_every':10}
        add(n,src,[stage_md('nvt',steps=60),dict(kind='mc',stage=mc),stage_md('nvt',steps=60,seed=20270102)])
    # Identify unique FCC lattice site missing in validated vacancy fixture,
    # move its nearest surviving neighbor there preserving persistent atom IDs.
    spec,raw=input_case('vacancy-initial')
    fullspec,fullraw=input_case('bulk-initial')
    temp=root/'_geometry';temp.mkdir()
    (temp/'vac.data').write_bytes(raw);(temp/'bulk.data').write_bytes(fullraw)
    vac=load_structure(temp/'vac.data',spec['type_mapping'],spec['boundary'])
    bulk=load_structure(temp/'bulk.data',fullspec['type_mapping'],fullspec['boundary'])
    distances=np.linalg.norm(find_mic((bulk.positions[:,None,:]-vac.positions[None,:,:]).reshape(-1,3),bulk.cell,pbc=True)[0].reshape(len(bulk),len(vac),3),axis=2)
    missing=np.flatnonzero(distances.min(axis=1)>1.)
    assert len(missing)==1
    site=bulk.positions[missing[0]]
    ix=int(np.argmin(distances[missing[0]]));assert 2.4<distances[missing[0],ix]<2.6
    shutil.rmtree(temp)
    for n,climb in [('12-vacancy-neb',False),('13-vacancy-ci-neb',True)]:
        add(n,'vacancy-initial',[dict(kind='neb',endpoint='configuration/endpoint.data',images=5,climb=climb,steps=350,fmax_eV_A=.08,endpoint_steps=300,endpoint_fmax_eV_A=.035)],endpoint=(ix,site))
    add('14-chgnet-nvt-npt','cell-initial',[stage_md('nvt',steps=100),stage_md('npt',steps=120,pressure_bar=0.,pdamp_fs=150.)],potential='chgnet')
    add('15-chgnet-vacancy-neb','vacancy-initial',[dict(kind='neb',endpoint='configuration/endpoint.data',images=5,climb=True,steps=350,fmax_eV_A=.08,endpoint_steps=300,endpoint_fmax_eV_A=.035)],potential='chgnet',endpoint=(ix,site))
    # Preparation uses exact validated single-point fixture, shared converted
    # model and native library identity. These are not counted in array.
    for e in ('ase','lammps'):
        p=root/'preflight'/e;shutil.copytree(root/'cases/03-bulk-nve'/e,p)
        sp,raw=input_case('bulk-initial',e);(p/'ase-job.json').write_text(json.dumps(sp,indent=2)+'\n');(p/'configuration/structure.data').write_bytes(raw)
    (root/'fixtures.json').write_text(json.dumps(cases,indent=2)+'\n');(root/'cases.txt').write_text('\n'.join(i['id'] for i in cases)+'\n')
    for f in (HERE/'hpc-workflows').iterdir():
        if f.is_file():shutil.copyfile(f,root/f.name)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('root',type=Path);a=p.parse_args();build(a.archive,a.root)
