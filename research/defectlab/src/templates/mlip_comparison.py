"""Independent static MLIP configurations; per-case atomic receipts, shared model."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from execute import write_json, require

def load(root):
    doc=json.loads((root/'mlip-comparison.json').read_text())
    manifest=doc['manifest']
    require(doc['schema']=='simsforge.mlip-comparison.v1' and manifest['schema']=='simsforge.energy-comparison.v1','Invalid comparison schema')
    cases=doc['cases']
    require(2<=len(cases)<=80 and len(manifest['cases'])==len(cases),'Invalid comparison case count')
    backend=cases[0]['spec']['backend']
    for i,(item,row) in enumerate(zip(cases,manifest['cases']),1):
        require(item['id']==row['id']==f'C{i:03}' and item['spec']['backend']==backend,'Inconsistent case ID or backend')
    return manifest,cases,backend

def run_case(root,manifest,cases,backend,i,check=False):
    item=cases[i-1]
    cid=item['id']
    row=dict(manifest['cases'][i-1])
    native=backend['engine']=='lammps'
    source=root/'configuration/comparison'/(cid+'.data')
    print(f'simsForge: {cid} {row["label"]}',flush=True)
    dest=root/'results/comparisons'/cid
    if not check:
        dest.mkdir(parents=True,exist_ok=False)
        row['status']='running'
        write_json(dest/'case.json',row)
    with tempfile.TemporaryDirectory(prefix='.simsforge-mlip-',dir=root) as tmp:
        task=Path(tmp)
        (task/'configuration').mkdir()
        shutil.copyfile(source,task/'configuration/structure.data')
        for name in ('execute.py','native_mace.py'):
            if (root/name).is_file():shutil.copyfile(root/name,task/name)
        if (root/'potentials').exists(): (task/'potentials').symlink_to(root/'potentials',target_is_directory=True)
        write_json(task/'ase-job.json',item['spec'])
        try:
            if native and check and i==1:
                subprocess.run([sys.executable,'execute.py','--convert'],cwd=task,check=True)
            command=([os.environ['MACE_MPI_LAUNCHER'],'-np','1'] if native else [])+[sys.executable,'execute.py']+(['--check'] if check else [])
            code=subprocess.run(command,cwd=task).returncode
            if check:
                require(code==0,f'{cid}: exact-configuration preflight failed')
                return 0
            if (task/'results').is_dir():
                for f in (task/'results').iterdir():f.rename(dest/f.name)
            shutil.copyfile(source,dest/'initial.data')
            row['returnCode']=code
            saved=json.loads((dest/'summary.json').read_text())
            require(saved['atom_count']==row['atom_count'],'Result atom count differs')
            row.update(status='converged' if code==0 and saved['status']=='complete' else 'nonconverged' if saved['status']=='not_converged' else 'failed',
                       energy_eV=saved['final_energy_eV'],force_norm_eV_A=saved['force_norm_eV_A'],
                       max_force_eV_A=saved['max_force_eV_A'],pressure_bar=saved['pressure_bar'],
                       volume_A3=saved['volume_A3'],final_box_lengths_A=saved['box_lengths_A'],
                       backend=saved['backend'])
        except Exception as e:
            if check:raise
            row.update(status='failed',error=str(e))
        write_json(dest/'case.json',row)
    return 0 if row['status']=='converged' else 2

def aggregate(root,manifest,backend):
    out=root/'results'
    out.mkdir(exist_ok=True)
    rows=[]
    for row in manifest['cases']:
        receipt=out/'comparisons'/row['id']/'case.json'
        try:
            saved=json.loads(receipt.read_text())
            require(all(saved.get(k)==row[k] for k in ('id','label','atom_count','counts')) and saved['status'] in ('converged','nonconverged','failed'),'Case not finalized or inconsistent')
            rows.append(saved)
        except Exception as e:
            rows.append(dict(row,status='failed',error=f'No valid completed case receipt: {e}'))
    # Do not subtract absolute energies if model identity differs between cases.
    def identity(row):
        b=row.get('backend',{})
        return tuple((k,b.get(k)) for k in ('engine','potential','model_sha256','source_sha256','converted_sha256','model_weights_sha256','head','effective_head','dtype','torch_version','mace_version','chgnet_version','ase_version','lammps_version'))
    reference=next((x for x in rows if x['status']=='converged'),None)
    if reference:
        signature=identity(reference)
        for row in rows:
            if row['status']=='converged' and identity(row)!=signature:
                row.update(status='failed',error='Calculator/runtime identity differs from the other cases')
    for row in rows:
        row['delta_energy_eV']=row['energy_eV']-rows[0]['energy_eV'] if row['status']==rows[0]['status']=='converged' else None
    result=dict(schema='simsforge.energy-comparison-results.v1',reference='C001',settings=manifest['settings'],
                boundary=manifest['boundary'],relationships=manifest.get('relationships',[]),cases=rows,
                energy_model={'pair_style':backend['potential'],'family':backend['engine'].upper(),'backend':backend,'force_convention':'maximum mobile atom force'})
    write_json(out/'energy-comparison.json',result)
    return 0 if all(row['status']=='converged' for row in rows) else 2

def run(root,check=False,case=None,combine=False):
    root=Path(root).resolve()
    manifest,cases,backend=load(root)
    if combine:return aggregate(root,manifest,backend)
    if case is not None:
        require(1<=case<=len(cases),'Case index out of bounds')
        return run_case(root,manifest,cases,backend,case)
    if not check:require(not (root/'results').exists(),'Archive previous results before rerunning')
    for i in range(1,len(cases)+1):
        run_case(root,manifest,cases,backend,i,check)
    return 0 if check else aggregate(root,manifest,backend)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--check',action='store_true')
    mode.add_argument('--case',type=int)
    mode.add_argument('--aggregate',action='store_true')
    args=p.parse_args()
    raise SystemExit(run(Path(__file__).resolve().parent,args.check,args.case,args.aggregate))
