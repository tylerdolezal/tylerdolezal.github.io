"""Single-rank CPU native MACE calculator adapter. Never falls back to ASE."""
import os
import subprocess
import tempfile
import shutil
import sys
import json
from pathlib import Path
from importlib import metadata
import numpy as np

BAR_PER_EV_A3 = 1602176.6208

def convert(root, backend, sha256, write_json, require):
    """Convert a trusted native checkpoint in a separate process, atomically."""
    source = root/backend['model_file']
    digest = sha256(source)
    require(digest == backend['model_sha256'], 'MACE source fingerprint mismatch')
    out = root/'potentials'/'converted'
    out.mkdir(exist_ok=True)
    converted = out/'mace.model-lammps.pt'
    receipt = out/'model.json'
    identity = dict(source_sha256=digest, requested_head=backend.get('head'), dtype='float64',
                    format='libtorch', mace_version=metadata.version('mace-torch'),
                    torch_version=metadata.version('torch'))
    if receipt.is_file() and converted.is_file():
        old = json.loads(receipt.read_text())
        if all(old.get(k)==v for k,v in identity.items()) and old.get('converted_sha256')==sha256(converted):
            return converted, old
    # This is the explicitly trusted, fingerprint-verified native checkpoint.
    os.environ.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1')
    import torch
    loaded=torch.load(source,map_location='cpu',weights_only=False)
    heads=getattr(loaded,'heads',None)
    if heads is None:
        require(not backend.get('head'),'Legacy checkpoint has no model.heads. Leave head blank.')
        identity['effective_head']='Default'
    else:
        heads=list(heads)
        require(len(heads)>0 and (not backend.get('head') or backend['head'] in heads),'Selected head is not present in the checkpoint')
        require(len(heads)==1 or backend.get('head'),'Multi-head checkpoint: explicitly select one model head')
        identity['effective_head']=backend.get('head') or str(heads[0])
    del loaded
    with tempfile.TemporaryDirectory(dir=out) as temporary:
        model = Path(temporary)/'mace.model'
        shutil.copyfile(source, model)
        # Legacy ScaleShiftMACE checkpoints lack .heads. No --head Default.
        command = [sys.executable,'-m','mace.cli.create_lammps_model',str(model),'--dtype','float64','--format','libtorch']
        if backend.get('head'):
            command += ['--head',backend['head']]
        subprocess.run(command,check=True,stdin=subprocess.DEVNULL,env={**os.environ,'TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD':'1'})
        artifact = Path(str(model)+'-lammps.pt')
        require(artifact.is_file() and artifact.stat().st_size>0, 'No exported LibTorch model')
        identity['converted_sha256'] = sha256(artifact)
        os.replace(artifact,converted)
        write_json(receipt,identity)
    return converted,identity

class NativeMACE:
    def __init__(self, atoms, root, spec, model, provenance, require):
        self.atoms, self.require = atoms, require
        self.provenance = provenance
        import lammps
        require(Path(lammps.__file__).resolve().is_relative_to(Path(os.environ['MACE_EXPECTED_PYROOT']).resolve()),
                'Wrong LAMMPS wrapper loaded')
        self.lmp = lammps.lammps(name=os.environ.get('MACE_LAMMPS_NAME',''),cmdargs=['-screen','none','-log','none'])
        try:
            self._initialize(root,spec,model)
        except BaseException:
            self.close()
            raise

    def _initialize(self, root,spec,model):
        lmp, require = self.lmp,self.require
        require(lmp.extract_setting('world_size')==1 and lmp.has_style('pair','mace'), 'Native one-rank pair_style mace required')
        expected=Path(os.environ['MACE_EXPECTED_LIBRARY']).resolve()
        paths={Path(line.split(maxsplit=5)[-1].strip()).resolve() for line in Path('/proc/self/maps').read_text().splitlines()
               if '/liblammps' in line and '.so' in line}
        require(paths=={expected},f'Loaded different LAMMPS library: {paths}')
        mpi_paths={Path(line.split(maxsplit=5)[-1].strip()).resolve() for line in Path('/proc/self/maps').read_text().splitlines()
                   if '/libmpi.so' in line}
        expected_mpi=Path(os.environ['MACE_EXPECTED_MPI_LIB']).resolve()
        require(mpi_paths=={expected_mpi},f'Loaded mismatched MPI library: {mpi_paths}')
        self.provenance.update(mpi_launcher=os.environ['MACE_MPI_LAUNCHER'],mpi_library=str(expected_mpi),
                               lammps_version=lmp.version(),library=str(expected),
                            source_checkout_commit=os.environ.get('MACE_LAMMPS_SOURCE_COMMIT'),
                            pair_style='mace no_domain_decomposition')
        require('"' not in str(root) and '"' not in str(model),'Unsafe path')
        for c in ['units metal','atom_style atomic','atom_modify map yes','boundary '+' '.join(spec['boundary']),
                  'newton on',f'read_data "{root/"configuration/structure.data"}"',
                  'pair_style mace no_domain_decomposition',f'pair_coeff * * "{model}" '+' '.join(spec['type_mapping']),
                  'velocity all set 0 0 0','thermo 20','thermo_style custom step pe pxx pyy pzz pxy pxz pyz fmax','thermo_modify norm no lost error']:
            lmp.command(c)
        self._initial=self.atoms.positions.copy()
        self.evaluate()
        delta=self.atoms.positions-self._initial
        pbc=self.atoms.pbc
        delta[:,pbc]-=self.atoms.cell.lengths()[pbc]*np.rint(delta[:,pbc]/self.atoms.cell.lengths()[pbc])
        require(np.max(np.abs(delta))<1e-7,'Native coordinates differ from source')

    def set_geometry(self, atoms):
        """Update one native evaluator for common MD, strain, MC and NEB.
        Single rank, fixed atom count/IDs; species changes are explicit.
        """
        require=self.require
        n=len(atoms)
        require(n==len(self.atoms) and np.array_equal(atoms.arrays['id'],self.atoms.arrays['id'])
                and np.array_equal(atoms.pbc,self.atoms.pbc),'Workflow native geometry identity changed')
        lengths=atoms.cell.lengths()
        require(np.allclose(atoms.cell.array,np.diag(lengths),rtol=0,atol=1e-10) and np.all(lengths>0),
                'Native workflow requires an orthogonal box')
        lo,hi,*_=self.lmp.extract_box()
        lo=np.asarray(lo)
        if not np.allclose(np.asarray(hi)-lo,lengths,rtol=0,atol=1e-10):
            require(np.all(atoms.pbc),'Variable-cell native workflow requires full periodicity')
            limits=' '.join(f'{axis} final {a:.17g} {a+b:.17g}' for axis,a,b in zip('xyz',lo,lengths))
            self.lmp.command('change_box all '+limits+' remap units box')
        xyz=atoms.get_positions(wrap=True)+lo
        require(np.isfinite(xyz).all(),'Nonfinite native workflow positions')
        local=int(self.lmp.extract_global('nlocal'))
        require(local==n,'Native workflow lost atoms')
        order=np.argsort(self.lmp.numpy.extract_atom('id')[:n])
        require(np.array_equal(self.lmp.numpy.extract_atom('id')[:n][order],atoms.arrays['id']),'Native workflow ID order mismatch')
        self.lmp.numpy.extract_atom('x')[:n][order]=xyz
        self.lmp.numpy.extract_atom('type')[:n][order]=atoms.arrays['type']
        self.atoms.set_cell(atoms.cell)
        self.atoms.numbers[:]=atoms.numbers
        self.atoms.arrays['type'][:]=atoms.arrays['type']
        self.atoms.positions[:]=xyz-lo

    def close(self):
        self.lmp.close()
        self.lmp.finalize()

    def evaluate(self):
        lmp, require = self.lmp,self.require
        lmp.command('run 0 post no')
        n=int(lmp.get_natoms())
        require(n==len(self.atoms),'Native atom count changed')
        order=np.argsort(lmp.numpy.extract_atom('id')[:n])
        def arr(k):return lmp.numpy.extract_atom(k)[:n][order].copy()
        require(np.array_equal(arr('id'),self.atoms.arrays['id']) and np.array_equal(arr('type'),self.atoms.arrays['type']),'Native ID/type mismatch')
        lo,hi,xy,yz,xz,pbc,_=lmp.extract_box()
        require(max(abs(xy),abs(yz),abs(xz))<1e-8 and np.array_equal(pbc,self.atoms.pbc)
                and np.allclose(np.asarray(hi)-lo,self.atoms.cell.lengths(),atol=1e-8,rtol=0),'Native box mismatch')
        self.atoms.positions[:]=arr('x')-lo
        forces=arr('f')
        e=float(lmp.get_thermo('pe'))
        xx,yy,zz,xy,xz,yz=-np.array([lmp.get_thermo(k) for k in ('pxx','pyy','pzz','pxy','pxz','pyz')])/BAR_PER_EV_A3
        stress=np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
        require(np.isfinite(e) and np.isfinite(forces).all() and np.isfinite(stress).all(),'Nonfinite native result')
        return e,forces,stress

    def minimize(self, algorithm, fmax, steps, logfile):
        require=self.require
        fixed=np.concatenate([c.get_indices() for c in self.atoms.constraints]) if self.atoms.constraints else np.array([],dtype=int)
        free=np.ones(len(self.atoms),dtype=bool);free[fixed]=False
        ids=self.atoms.arrays['id'][fixed]
        before=self.atoms.positions.copy()
        initial=self.evaluate()[0]
        for i in range(0,len(ids),100):
            self.lmp.command('group frozen id '+' '.join(map(str,ids[i:i+100])))
        if len(ids):self.lmp.command('fix hold frozen setforce 0 0 0')
        try:
            self.lmp.command('min_style '+('cg' if algorithm=='CG' else 'fire'))
            self.lmp.command('min_modify norm max dmax 0.1')
            self.lmp.command(f'minimize 0.0 {fmax/2:.16g} {steps} {steps*10}')
        finally:
            if len(ids):self.lmp.command('unfix hold')
        energy,forces,_=self.evaluate()
        achieved=float(np.linalg.norm(forces[free],axis=1).max())
        delta=self.atoms.positions[fixed]-before[fixed]
        pbc=self.atoms.pbc
        delta[:,pbc]-=self.atoms.cell.lengths()[pbc]*np.rint(delta[:,pbc]/self.atoms.cell.lengths()[pbc])
        require(np.allclose(delta,0,atol=1e-7,rtol=0),'Frozen positions changed')
        require(energy<=initial+1e-5,'Relaxation increased energy')
        return dict(algorithm=algorithm,steps=None,target_fmax_eV_A=fmax,achieved_fmax_eV_A=achieved,converged=achieved<=fmax)
