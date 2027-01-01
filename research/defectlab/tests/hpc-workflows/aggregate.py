"""Audit workflow results; no success inferred from scheduler completion."""
import csv,gzip,json,math,sys,os,tempfile
from pathlib import Path
import numpy as np
SHA='2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5'
def read(p): return json.loads(p.read_text())
def require(ok,msg):
    if not ok: raise ValueError(msg)
def atomic(p,d):
    with tempfile.NamedTemporaryFile('w',dir=p.parent,delete=False) as f:
        json.dump(d,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno());name=f.name
    os.replace(name,p)
def structure(path):
    text=path.read_text();rows=text.split('Atoms # atomic')[1].strip().splitlines()
    a=np.array([list(map(float,r.split()[:5])) for r in rows])
    bounds=np.array([list(map(float,next(l for l in text.splitlines() if l.endswith(k+'lo '+k+'hi')).split()[:2])) for k in 'xyz'])
    return a[np.argsort(a[:,0])],bounds
def delta(a,b,bound,pbc):
    d=a-b
    for j,v in enumerate(pbc):
        if v=='p':d[:,j]-=bound[j]*np.rint(d[:,j]/bound[j])
    return np.linalg.norm(d,axis=1)
def compare(item,root):
    case=root/'cases'/item['id']; records=[]
    for engine in item['engines']:
        p=case/engine
        require((p/'exit.code').read_text().strip()=='0',f'{engine} failed')
        x=read(p/'results/summary.json');spec=read(p/'ase-job.json')
        require(x['status']=='complete' and len(x['stages'])==len(item['stages']),f'{engine} incomplete')
        b=x['backend'];require(b['engine']==engine and b['potential']==item['potential'] and b['structure_sha256']==item['structure_sha256'], 'Incorrect backend or input')
        if item['potential']=='mace':
            require(b.get('model_sha256',b.get('source_sha256'))==SHA,'Wrong checkpoint')
            if engine=='lammps':
                require(b.get('mpi_launcher') and b.get('mpi_library'),'Missing MPI provenance')
        require(x['atom_count']==item['count'],'Atom count mismatch')
        a,bounds=structure(p/'results/final.data');orig,orig_bounds=structure(p/'configuration/structure.data')
        require(np.array_equal(a[:,0],orig[:,0]),'Persistent IDs changed')
        fixed=np.isin(a[:,0],spec.get('frozen_atom_ids',[]))
        if fixed.any():
            require(np.max(delta(a[fixed,2:],orig[fixed,2:],np.diff(bounds,axis=1)[:,0],spec['boundary']))<1e-7,'Frozen atoms moved')
        for i,(s,t) in enumerate(zip(item['stages'],x['stages']),1):
            k=s['kind'];require(t['kind']==k,'Stage order mismatch')
            if k in ('minimize','neb'):require(t['converged'],f'{k} not converged')
            if k in ('nve','nvt','npt'):
                require(t['steps']==s['steps'] and t['samples']>=2,'Missing MD samples')
                require(t['final']['volume_A3']>0 and t['final']['temperature_K']>0,'Unphysical MD state')
                if k=='nve':require(t['max_nve_energy_drift_eV']/item['count']<=.001,'NVE energy drift >1 meV/atom')
            if k=='strain':require(len(t['curve'])==s['increments'],'Incomplete stress-strain curve')
            if k=='mc':require(t['attempts']==s['stage']['attempts'] and t['max_rollback_error_eV']<=1e-6,'MC attempts or rollback failed')
            if k=='neb':require(len(t['energies_eV'])==s['images'] and t['barrier_eV']>=0,'Incomplete NEB path')
            if i>1:
                require(abs(t['stage_initial_energy_eV']-x['stages'][i-2]['stage_final_energy_eV'])<1e-5,'Stage energy continuity lost')
        records.append((p,x,a,bounds))
    if len(records)==1:return {'passed':True,'scope':'ASE CHGNet standalone completion','review_required':True}
    (pa,x,a,abox),(pb,y,b,bbox)=records
    require(np.array_equal(a[:,:2],b[:,:2]),'Final IDs/types differ')
    lengths=np.diff(abox,axis=1)[:,0]
    rms=float(np.sqrt(np.mean(delta(a[:,2:],b[:,2:],lengths,x['boundary'])**2)))
    de=abs(x['final_energy_eV']-y['final_energy_eV'])
    dl=float(np.max(np.abs(abox-bbox)))
    # These are smoke-tolerance criteria, not long-run statistical assertions.
    require(de/item['count']<=.001 and rms<=.02 and dl<=.02,'Cross-backend final state outside validation tolerances')
    details=[]
    for i,(s,t) in enumerate(zip(x['stages'],y['stages']),1):
        k=s['kind'];m={'kind':k}
        if k=='neb':
            m['barrier_difference_eV']=abs(s['barrier_eV']-t['barrier_eV'])
            require(m['barrier_difference_eV']<=.02,'NEB barrier differs > 0.02 eV')
        if k in ('nve','nvt','npt'):
            m['temperature_difference_K']=abs(s['final']['temperature_K']-t['final']['temperature_K'])
            m['volume_difference_A3']=abs(s['final']['volume_A3']-t['final']['volume_A3'])
            require(m['temperature_difference_K']<=2,'Final temperatures differ >2 K')
        if k=='strain':
            m['max_stress_difference_eV_A3']=max(abs(q['axis_stress_eV_A3']-r['axis_stress_eV_A3']) for q,r in zip(s['curve'],t['curve']))
            require(m['max_stress_difference_eV_A3']<=.001,'Strain stress mismatch')
        if k=='mc':
            def moves(p):
                with gzip.open(p/'results'/f'stage-{i:03}-mc'/'history.csv.gz','rt') as f:return list(csv.DictReader(f))
            h,j=moves(pa),moves(pb)
            require(len(h)==len(j)==s['attempts'],'MC history incomplete')
            require(all({k:v for k,v in r.items() if k!='state_E_eV'}=={k:v for k,v in q.items() if k!='state_E_eV'} for r,q in zip(h,j)),'Seeded MC decisions differ')
            m['identical_mc_decisions']=len(h)
        details.append(m)
    return dict(passed=True,energy_difference_eV=de,coordinate_rms_A=rms,box_max_difference_A=dl,stages=details)
def main():
    root=Path(sys.argv[1]);items=read(Path('fixtures.json'));cases={}
    for item in items:
        try:cases[item['id']]=compare(item,root)
        except Exception as e:cases[item['id']]={'passed':False,'error':str(e)}
    gb={}
    try:
        for e in ('ase','lammps'):
            x,y=[read(root/'cases'/n/e/'results/summary.json') for n in ('01-gb-tight-from-ase','02-gb-tight-from-lammps')]
            gb[e]=abs(x['final_energy_eV']-y['final_energy_eV'])
    except Exception as e:gb['error']=str(e)
    report=dict(total=len(cases),passed_count=sum(v['passed'] for v in cases.values()),passed=all(v['passed'] for v in cases.values()),gb_cross_start_energy_difference_eV=gb,independent_basin_review_required=True,cases=cases)
    atomic(root/'summary.json',report);print(f"{report['passed_count']}/{report['total']} case groups passed; GB endpoint basin and CHGNet controls require review.")
    return 0 if report['passed'] else 2
if __name__=='__main__':raise SystemExit(main())
