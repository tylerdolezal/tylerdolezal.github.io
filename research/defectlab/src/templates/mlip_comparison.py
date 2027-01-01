"""Run independent static configurations through the same selected calculator.
Each case has a fresh process and one shared immutable checkpoint; no repeated
copies of large model files. Failures are preserved, never used in differences.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from execute import write_json, require, sha256

def run(root,check=False):
    doc=json.loads((root/'mlip-comparison.json').read_text())
    manifest=doc['manifest']
    require(doc['schema']=='simsforge.mlip-comparison.v1' and manifest['schema']=='simsforge.energy-comparison.v1','Invalid comparison schema')
    cases=doc['cases']
    require(2<=len(cases)<=80 and len(manifest['cases'])==len(cases),'Invalid comparison case count')
    backend=cases[0]['spec']['backend']
    native=backend['engine']=='lammps'
    out=root/'results'
    rows=[dict(c,status='pending') for c in manifest['cases']]
    result=dict(schema='simsforge.energy-comparison-results.v1',reference='C001',settings=manifest['settings'],
                boundary=manifest['boundary'],relationships=manifest.get('relationships',[]),cases=rows,
                energy_model={'pair_style':backend['potential'],'family':backend['engine'].upper(),'backend':backend,'force_convention':'maximum mobile atom force'})
    if not check:
        out.mkdir(exist_ok=False)
        (out/'comparisons').mkdir()
    def record():
        if check:return
        for r in rows:
            r['delta_energy_eV']=r['energy_eV']-rows[0]['energy_eV'] if r['status']==rows[0]['status']=='converged' else None
        write_json(out/'energy-comparison.json',result)
    record()
    for i,item in enumerate(cases,1):
        cid=f'C{i:03}'
        row=rows[i-1]
        require(row['id']==item['id']==cid and item['spec']['backend']==backend,'Inconsistent case ID or backend')
        source=root/'configuration/comparison'/(cid+'.data')
        print(f'simsForge: {cid} {row["label"]}',flush=True)
        with tempfile.TemporaryDirectory(prefix='.simsforge-mlip-',dir=root) as tmp:
            task=Path(tmp)
            (task/'configuration').mkdir()
            shutil.copyfile(source,task/'configuration/structure.data')
            for name in ('execute.py','native_mace.py'):
                if (root/name).is_file():shutil.copyfile(root/name,task/name)
            if (root/'potentials').exists(): (task/'potentials').symlink_to(root/'potentials',target_is_directory=True)
            write_json(task/'ase-job.json',item['spec'])
            row['status']='running';record()
            try:
                if native and check and i==1:
                    subprocess.run([sys.executable,'execute.py','--convert'],cwd=task,check=True)
                command=(['mpirun','-np','1'] if native else [])+[sys.executable,'execute.py']+(['--check'] if check else [])
                code=subprocess.run(command,cwd=task).returncode
                if check:
                    require(code==0,f'{cid}: exact-configuration preflight failed')
                    continue
                dest=out/'comparisons'/cid
                if (task/'results').is_dir():
                    (task/'results').rename(dest)
                else:dest.mkdir()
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
            record()
    return 0 if check or all(r['status']=='converged' for r in rows) else 2

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    raise SystemExit(run(Path(__file__).resolve().parent,args.check))
