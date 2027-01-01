"""Compare identical static geometries and short seeded MC histories.
Independent minimizers are reviewed separately, not mistaken for parity.
"""
import csv,gzip,json,sys,math,tempfile,os
from pathlib import Path
import numpy as np

def read(p):return json.loads(p.read_text())
def atomic(p,d):
    with tempfile.NamedTemporaryFile('w',dir=p.parent,delete=False) as f:
        json.dump(d,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno());name=f.name
    os.replace(name,p)
def status(p):return int((p/'exit.code').read_text())
def history(p):
    with gzip.open(p/'results/mc_001/history.csv.gz','rt') as f:return list(csv.DictReader(f))
def force(p):
    with (p/'results/forces.csv').open() as f:
        rows=list(csv.DictReader(f))
    return np.array([[int(r['atom_id']),float(r['fx_eV_A']),float(r['fy_eV_A']),float(r['fz_eV_A'])] for r in rows])
def check_model(a,b):
    assert a.get('model_sha256')==b.get('source_sha256')=='2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5','Mismatched source checkpoint'
    assert a.get('head')==b.get('effective_head'),'Model head mismatch'
    assert a['engine']=='ase' and b['engine']=='lammps','Engine mismatch'
def compare(root,item):
    a=root/'cases'/item['id']/'ase';b=root/'cases'/item['id']/'lammps';kind=item['stage']['kind']
    code=[status(a),status(b)]
    if kind=='energy' or kind=='minimization':
        x,y=[read(p/'results/summary.json') for p in (a,b)]
        check_model(x['backend'],y['backend'])
        assert x['atom_count']==y['atom_count']==item['count']
        de=abs(x['final_energy_eV']-y['final_energy_eV'])
        if kind=='minimization':
            return dict(passed=code==[0,0] and x['status']==y['status']=='complete',review_required=True,
                        energy_difference_eV=de,ase=x['relaxation'],lammps=y['relaxation'],exit_codes=code)
        f,g=force(a),force(b);assert np.array_equal(f[:,0],g[:,0]),'Atom IDs differ'
        df=float(np.max(np.abs(f[:,1:]-g[:,1:])))
        ds=float(np.max(np.abs(np.asarray(x['stress_eV_A3'])-y['stress_eV_A3'])))
        tol=max(1e-4,item['count']*1e-6)
        return dict(passed=code==[0,0] and de<=tol and df<=1e-4 and ds<=1e-5,energy_abs_eV=de,force_abs_eV_A=df,stress_abs_eV_A3=ds,energy_tolerance_eV=tol)
    x,y=[read(p/'results/mc_001/summary.json') for p in (a,b)]
    check_model(x['calculator_provenance'],y['calculator_provenance'])
    h,j=history(a),history(b)
    moves=[tuple((k,v) for k,v in r.items() if k!='state_E_eV') for r in h]
    moves2=[tuple((k,v) for k,v in r.items() if k!='state_E_eV') for r in j]
    vals=[abs(float(r['state_E_eV'])-float(s['state_E_eV'])) for r,s in zip(h,j) if r['state_E_eV'] and s['state_E_eV']]
    err=max(vals+[abs(x['final_energy_eV']-y['final_energy_eV'])])
    decisions={k:sum(r['decision']==k for r in h) for k in set(r['decision'] for r in h)}
    return dict(passed=code==[0,0] and len(h)==len(j)==item['stage']['attempts'] and moves==moves2 and err<=1e-4,
                identical_decisions=moves==moves2,max_accepted_energy_abs_eV=err,decisions=decisions,
                rollback_audits=[x['rollback_energy_audits'],y['rollback_energy_audits']],max_rollback_error_eV=[x['max_rollback_error_eV'],y['max_rollback_error_eV']],
                final_interstitials=[x.get('final_interstitials'),y.get('final_interstitials')])
def main():
    root=Path(sys.argv[1]);items=read(Path('fixtures.json'));results={}
    for item in items:
        try:results[item['id']]=compare(root,item)
        except Exception as err:results[item['id']]={'passed':False,'error':str(err)}
    passed=all(r['passed'] for r in results.values())
    report={'passed':passed,'ready_for_release_review':passed,'independent_relaxations_require_review':True,
            'total':len(results),'passed_count':sum(r['passed'] for r in results.values()),'cases':results}
    atomic(root/'summary.json',report);print(f"{report['passed_count']}/{report['total']} paired cases passed. Independent relaxations require review.")
    return 0 if passed else 2
if __name__=='__main__':raise SystemExit(main())
