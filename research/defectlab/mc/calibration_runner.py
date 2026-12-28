"""Bulk fixed-volume LAMMPS sampler and CLI for coupled SGC calibration."""
from contextlib import contextmanager
import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import tempfile
from pathlib import Path
import sys

import numpy as np

from .calibration import calibrate, KB_EV_K
from .sampling_statistics import POLICY, MIN_ESS, MAX_RHAT
from .engine import LammpsState, SemiGrandCanonical, CombinedMoves, SharedRandom

SCHEMA='simsforge.sgc-calibration-input.v1'
# Match the standard Simulation Designer CG minimization defaults. These are
# iteration/evaluation caps, not a fixed number of steps.
INITIAL_RELAXATION={'algorithm':'cg','etol':1e-10,'ftol_eV_A':1e-8,'max_iterations':10000,'max_evaluations':100000,'fixed_volume':False,'cell_relaxation':'isotropic','target_pressure_bar':0.0,'vmax':0.001}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))


def atomic_json(p, value):
    p=Path(p);temp=p.with_suffix(p.suffix+'.tmp')
    temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    temp.replace(p)


def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for buf in iter(lambda:f.read(1024*1024),b''):
            h.update(buf)
    return h.hexdigest()


def positive_int(value, name, low=1, high=None):
    require(type(value) is int and value>=low and (high is None or value<=high),f'Invalid {name}.')
    return value


def bind_config(p, design, metadata):
    require(p.get('schema')==SCHEMA,'Unsupported calibration input schema.')
    require(p.get('ensemble','fixed_volume')=='fixed_volume','This calibration runner supports fixed-volume frozen bulk only.')
    geometry=metadata.get('geometry')
    require(geometry in (None,'bulk') and not metadata.get('defect_inserted') and not metadata.get('defect') and not metadata.get('frozen_atom_ids') and not (metadata.get('mechanical') or {}).get('enabled'),
        'Use a bulk structure without defects or mechanical boundaries, not a bicrystal.')
    require(geometry=='bulk' or p.get('confirm_manual_bulk') is True,
        'For a manually imported bulk structure, explicitly set confirm_manual_bulk to true.')
    st=design['structure']
    require(st.get('boundary')==['p']*3 and st.get('atom_style')=='atomic','Use a periodic orthogonal atomic bulk structure.')
    act=p.get('active_types')
    require(isinstance(act,list) and len(act)>=2 and all(type(t) is int and t>0 for t in act)
        and len(set(act))==len(act),'Select at least two distinct positive active LAMMPS type IDs.')
    actual=design['potential']['manual'].get('atom_type_mapping',[])
    require(isinstance(actual,list),'Missing atom-type-to-element mapping in the Designer export.')
    names={str(t):actual[t-1] if t<=len(actual) else None for t in act}
    require(all(isinstance(e,str) and e for e in names.values()) and len(set(names.values()))==len(act),
        'Map every calibration type to a distinct chemical element in the potential.')
    ref=p.get('reference_type')
    require(type(ref) is int and ref in act,'Choose one active chemical species as the reference.')
    target=p.get('target_fractions',{})
    require(isinstance(target,dict) and set(target)==set(names) and all(type(v) in (int,float) and
        math.isfinite(v) and 0<v<1 for v in target.values()) and abs(sum(target.values())-1.0)<=1e-8,
        'Enter positive active-species fractions summing to one (not at.%). For zero target, omit the species.')
    sampler=p.get('sampling',{})
    require(isinstance(sampler,dict),'Sampling settings must be an object.')
    sampling={
        'replicas':positive_int(sampler.get('replicas',2),'replica count',2,16),
        'burn_sweeps':positive_int(sampler.get('burn_sweeps',5),'burn-in sweeps',0),
        'production_sweeps':positive_int(sampler.get('production_sweeps',20),'production sweeps'),
        'sample_every_sweeps':positive_int(sampler.get('sample_every_sweeps',1),'sampling stride in sweeps'),
        'seed':positive_int(sampler.get('seed',937722),'random seed',1,2147483647)}
    minimum=positive_int(p.get('min_blocks',12),'minimum complete blocks',4)
    snapshots=sampling['production_sweeps']//sampling['sample_every_sweeps']
    needed=max(2,(minimum+sampling['replicas']-1)//sampling['replicas'])
    automatic_block=max(2,min(8,snapshots//needed))
    block=positive_int(p.get('block_samples',automatic_block),'block size in snapshots',2)
    # Short sampling is permitted; the statistics routine reports insufficient
    # evidence rather than certifying a result without enough complete blocks.
    temp=p.get('temperature_K')
    require(type(temp) in (int,float) and math.isfinite(temp) and 1e-6<=temp<=1e6,'Enter a positive temperature in K.')
    if 'swap_types' in p or 'swap_move_fraction' in p:
        swap=p.get('swap_types');fraction=p.get('swap_move_fraction')
        require(isinstance(swap,list) and len(swap)==2 and len(set(swap))==2 and all(type(t) is int and t in act for t in swap),
                'Calibration swap types must be two distinct active species.')
        require(type(fraction) in (int,float) and 0<fraction<1,'Calibration swap fraction must be strictly between zero and one.')
    return {**p,'sampling':sampling,'block_samples':block,'min_blocks':minimum,'element_by_type':names,'initial_relaxation':dict(INITIAL_RELAXATION)}


@contextmanager
def launch(comm=None,initialize='sims_file/initialize.in',log='none'):
    try:
        from lammps import lammps
    except (ImportError,OSError) as e:
        raise RuntimeError('Install the LAMMPS Python module and its shared library; an lmp executable alone is not enough.') from e
    lmp=lammps(**({'comm':comm} if comm is not None else {}),cmdargs=['-screen','none','-log',str(log)])
    try:
        # Do not execute the supplied job's main file or any protocol stages.
        lmp.file(str(initialize))
        lmp.file('sims_file/potential.mod')
        state=LammpsState(lmp,comm=comm)
        require(state.size==(comm.Get_size() if comm is not None else 1),'Unexpected LAMMPS rank count.')
        return_box=state.box
        require(return_box[2].all(),'Bulk calibration requires a fully periodic box.')
        yield lmp,state
    finally:
        lmp.close()


def prepare_relaxed_bulk(config, work, out, comm=None):
    """Minimize the imported chemistry once, at zero pressure, before any MC.

    Every sampler then reads the same saved atomic coordinates. Reinitializing
    LAMMPS or randomizing the substitutional labels does not minimize again.
    work is a private, relative path inside the extracted job.
    """
    rank=comm.Get_rank() if comm is not None else 0
    snapshot=work/'relaxed.data'
    log=work/'relaxation.log'
    initialize=work/'initialize.in'
    options=config['initial_relaxation']
    if rank==0:
        print('Initial isotropic zero-pressure CG minimization',flush=True)
    try:
        with launch(comm,log=log) as (lmp,state):
            ids,labels,_=state.arrays()
            active_count=int(np.count_nonzero(np.isin(labels,config['active_types'])))
            require(active_count>0,'None of the selected calibration species are populated.')
            require(active_count==len(labels),'This bulk calibrator requires all occupied substitutional types to participate. Do not include fixed spectators or interstitials.')
            require(all(t<=state.ntypes for t in config['active_types']),'At least one active species is not declared in the data file.')
            lo,hi,periodic=state.box
            initial_energy=state.score()
            initial_pressure=float(lmp.get_thermo('press'))
            lmp.command('min_style cg')
            lmp.command('fix sf_initial_relax all box/relax iso 0.0 vmax 0.001')
            lmp.command(f"minimize {options['etol']} {options['ftol_eV_A']} {options['max_iterations']} {options['max_evaluations']}")
            lmp.command("unfix sf_initial_relax")
            final_energy=state.score()
            final_pressure=float(lmp.get_thermo("press"))
            ids_after,labels_after,_=state.arrays()
            require(np.array_equal(ids_after,ids) and np.array_equal(labels_after,labels),'Initial relaxation changed atom IDs or species.')
            lo_after,hi_after,periodic_after=state.read_box()
            scale=(hi_after-lo_after)/(hi-lo)
            require(np.array_equal(periodic,periodic_after) and np.allclose(scale,scale[0],rtol=1e-8,atol=1e-10),'Initial relaxation changed periodicity or cell shape.')
            require(math.isfinite(initial_pressure) and math.isfinite(final_pressure),'Nonfinite relaxation pressure.')
            require(final_energy<=initial_energy+max(1e-8,abs(initial_energy)*1e-10),'CG relaxation increased the potential energy.')
            lmp.command(f'write_data {snapshot.as_posix()} nocoeff')
            cell={'atom_count':len(labels),'active_atom_count':active_count,'pbc':periodic.tolist(),
                  'volume_A3':float(np.prod(hi_after-lo_after)),'box_lengths_A':(hi_after-lo_after).tolist(),
                  'lammps_version':lmp.version()}
    finally:
        if rank==0 and log.is_file():
            shutil.copyfile(log,out/'relaxation.log')
    if rank==0:
        require(snapshot.is_file() and snapshot.stat().st_size>0,'LAMMPS did not save the relaxed bulk structure.')
        shutil.copyfile(snapshot,out/'relaxed.data')
        # Preserve the original generated initialization, changing only its
        # read_data command to address the one-time, force-relaxed snapshot.
        original=Path('sims_file/initialize.in').read_text(encoding='utf-8')
        prepared,n=re.subn(r'(?m)^read_data configuration/structure\.data[ \t]*$',
                          'read_data '+snapshot.as_posix(),original)
        require(n==1,'Cannot bind the relaxed structure to the generated initialization script.')
        initialize.write_text(prepared,encoding='utf-8')
        match=re.search(r'Stopping criterion\s*=\s*([^\r\n]+)',log.read_text(encoding='utf-8',errors='replace')) if log.is_file() else None
        criterion=match[1].strip() if match else 'not reported'
        converged=criterion.lower() in ('energy tolerance','force tolerance') and abs(final_pressure)<=100.0
        report={**options,'minimization_count':1,'status':'converged' if converged else 'warning',
                'stopping_criterion':criterion,'initial_energy_eV':initial_energy,'final_energy_eV':final_energy,
                'initial_volume_A3':float(np.prod(hi-lo)),'initial_box_lengths_A':(hi-lo).tolist(),
                'initial_pressure_bar':initial_pressure,'final_pressure_bar':final_pressure,
                'cell':cell,'policy':'isotropic_zero_pressure_cg.v1',
                'relaxed_structure':'relaxed.data','relaxed_structure_sha256':digest(out/'relaxed.data'),
                'log':'relaxation.log','sampling_positions':'same fixed relaxed coordinates for every replica and iteration'}
        atomic_json(out/'relaxation.json',report)
        if not converged:
            print('WARNING: initial CG did not report an energy/force tolerance stop: '+criterion+
                  '. Inspect relaxation.log; composition convergence is conditional on the saved geometry.',flush=True)
    else:
        report=None
    if comm is not None:
        report=comm.bcast(report,root=0)
    return initialize,active_count,cell,report


def estimate_initial_mu(config, initialize, comm=None):
    """Dilute substitution energies on the fixed, relaxed input geometry.

    The temporary all-reference state is never used as a production structure.
    No trial is minimized. This ideal-mixing seed is not a calibrated value.
    """
    ref=config['reference_type']
    costs={}
    with launch(comm,initialize) as (lmp,state):
        ids,labels,coords=state.arrays()
        for atom,old in zip(ids,labels):
            if int(old)!=ref:
                state.transmute(int(atom),int(old),ref)
        base=state.score()
        # Deterministic spread through atom IDs; average up to four sites.
        sites=ids[np.unique(np.linspace(0,len(ids)-1,min(4,len(ids)),dtype=int))]
        for t in config['active_types']:
            if t==ref: continue
            samples=[]
            for atom in sites:
                state.transmute(int(atom),ref,t)
                samples.append(state.score()-base)
                state.transmute(int(atom),t,ref)
            costs[str(t)]=[float(x) for x in samples]
    target=config['target_fractions']
    mu={str(ref):0.}
    for t,values in costs.items():
        mu[t]=float(np.mean(values))+KB_EV_K*config['temperature_K']*math.log(target[t]/target[str(ref)])
    return mu,{'method':'dilute_transmutation_ideal_mixing','reference_type':ref,
               'site_costs_eV':costs,'site_count':len(sites),
               'geometry':'pure-reference labels at the fixed once-relaxed input coordinates; no additional minimization'}


def choose_initial_mu(config, initialize, fingerprints, comm=None):
    mode=config.get('initial_guess_mode','manual' if 'initial_delta_mu_eV' in config else 'auto')
    require(mode in ('auto','manual'),'Invalid initial guess mode.')
    if mode=='manual':
        return config.get('initial_delta_mu_eV',dict.fromkeys(map(str,config['active_types']),0.)),{'method':'manual'}
    hint=config.get('knowledge_seed')
    if isinstance(hint,dict) and isinstance(hint.get('fingerprints'),dict):
        required={k:v for k,v in fingerprints.items() if k.startswith('potentials/') or k in ('configuration/structure.data','sims_file/potential.mod','sims_file/initialize.in')}
        if hint.get('initial_relaxation_policy')=='isotropic_zero_pressure_cg.v1' and hint['fingerprints']==required and hint.get('temperature_K')==config['temperature_K'] and hint.get('target_fractions')==config['target_fractions'] and hint.get('reference_type')==config['reference_type']:
            values=hint.get('delta_mu_eV')
            if isinstance(values,dict) and set(values)==set(map(str,config['active_types'])) and values.get(str(config['reference_type']))==0 and all(type(v) in (int,float) and math.isfinite(v) for v in values.values()):
                return values,{'method':'knowledge_library','record_id':hint.get('record_id'),'source_kind':hint.get('source_kind'),'source_fractions':hint.get('source_fractions'),'ideal_mixing_adjustment':hint.get('ideal_mixing_adjustment',False)}
    return estimate_initial_mu(config,initialize,comm)


def configure_statistics_sampling(config, active_count):
    p=config['sampling']
    finish=p['production_sweeps']*active_count
    legacy_stride=p['sample_every_sweeps']*active_count
    stride=max(1,math.ceil(finish/10000),min(legacy_stride,max(1,active_count//20)))
    p['sample_every_attempts']=stride
    config['block_samples']=max(2,config['block_samples']*legacy_stride//stride)
    return stride


class BulkSampler:
    def __init__(self,config,output,active_count,comm=None,initialize=None):
        self.c=config;self.output=output;self.active_count=active_count;self.initialize=initialize
        self.comm=comm;self.rank=comm.Get_rank() if comm is not None else 0
        self.active=config['active_types'];self.reference=config['reference_type']
        self.expected=np.array([config['target_fractions'][str(t)] for t in self.active],dtype=float)
        self.expected/=self.expected.sum()

    def __call__(self,delta_mu,iteration,full=False):
        c=self.c;p=c['sampling']
        nth=positive_int(iteration,'calibration iteration',0)
        folder=self.output/(f'iteration-{nth:03d}'+('-full' if full else ''))
        if self.rank==0: folder.mkdir(exist_ok=False)
        if self.comm is not None: self.comm.Barrier()
        traces=[];summary=[];directions=[]
        watch=c.get('watchdog',True) and len(self.active)==2 and not full
        solute=next((t for t in self.active if t!=self.reference),None)
        target=c['target_fractions'].get(str(solute),0)
        burn=p['burn_sweeps']*self.active_count
        finish=p['production_sweeps']*self.active_count
        # Scalar composition histories: up to 20 observations per sweep,
        # capped at 10,000 per replica per trial. No structures or move logs.
        stride=p.get('sample_every_attempts') or max(1,math.ceil(finish/10000),min(p['sample_every_sweeps']*self.active_count,max(1,self.active_count//20)))
        for index in range(p['replicas']):
            seed=int(np.random.SeedSequence([p['seed'],nth,index]+([1] if full else [])).generate_state(1)[0])
            sample_rng=np.random.default_rng(seed ^ 0x5A77D113)
            spec={'active_types':self.active,'reference_type':self.reference,
                  'delta_mu_eV':{str(t):delta_mu[str(t)] for t in self.active}}
            with (launch(self.comm,self.initialize) if self.initialize is not None else launch(self.comm)) as (lmp,state):
                ids,labels,coords=state.arrays()
                pool=np.flatnonzero(np.isin(labels,self.active))
                require(len(pool)==self.active_count,'Active substitutional count changed between replicas.')
                initial='relaxed input labels' if index==0 else 'independently randomized target mixture'
                if index:
                    desired=sample_rng.choice(self.active,size=len(pool),p=self.expected)
                    for pos,new in zip(pool,desired):
                        old=int(labels[pos])
                        if old!=int(new):state.transmute(int(ids[pos]),old,int(new))
                if 'swap_types' in c:
                    strategy=CombinedMoves(state,{**spec,'kind':'hybrid_c_sgc','swap_types':c['swap_types'],'swap_move_fraction':c['swap_move_fraction']})
                    sgc=strategy.sgc
                else:
                    strategy=sgc=SemiGrandCanonical(state,spec)
                rng=SharedRandom(seed,state)
                energy=state.score()
                strategy.audit(strategy.labels)
                initial_counts={str(t):sgc.population[t] for t in self.active}
                local=[];recent=[];direction=0
                for n in range(1,burn+finish+1):
                    u=rng.random()
                    energy,_ = strategy.trial(n,energy,math.log(u) if u else -math.inf,rng,c['temperature_K'])
                    if n>burn and (n-burn)%stride==0:
                        local.append([sgc.population[t]/self.active_count for t in self.active])
                    if watch and n%self.active_count==0:
                        error=sgc.population[solute]/self.active_count-target
                        recent.append(error)
                        if n>=7*self.active_count and len(recent)>=3:
                            tail=recent[-3:]
                            direction=1 if min(tail)>0.20 else (-1 if max(tail)<-0.20 else 0)
                            if self.comm is not None: direction=self.comm.bcast(direction if self.rank==0 else None,root=0)
                            if direction: break
                strategy.audit(strategy.labels)
                traces.append(local);directions.append(direction)
                summary.append({'replica':index+1,'seed':seed,'start':initial,'initial_counts':initial_counts,
                    'final_counts':{str(t):sgc.population[t] for t in self.active},'burn_attempts':min(n,burn),
                    'production_attempts':max(0,n-burn),'watchdog_direction':direction,'attempts_completed':n,'sample_every_attempts':stride,'samples':len(local),'accepted_transmutations_including_burn':sgc.accepted,
                    'canonical_attempts':getattr(strategy,'swap_attempts',0),'accepted_swaps':getattr(strategy,'swap_accepted',0),'transmutation_attempts':sgc.proposals,'max_position_drift_A':state.max_drift,'max_rollback_error_eV':state.max_rollback})
        consensus=bool(directions and directions[0] and all(v==directions[0] for v in directions))
        if self.rank==0:
            with (folder/'occupancy.csv').open('x',newline='',encoding='utf-8') as fh:
                writer=csv.writer(fh);writer.writerow(['replica','post_burn_attempt',*map(str,self.active)])
                for r,trace in enumerate(traces,1):
                    for j,row in enumerate(trace,1):writer.writerow([r,j*stride,*row])
            atomic_json(folder/'sampling.json',{'schema':'simsforge.calibration-sampling.v2','delta_mu_eV':delta_mu,'sample_every_attempts':stride,'replicas':summary})
        if consensus:
            return {'watchdog':'runaway','direction':directions[0],'replicas':summary}
        if any(directions):
            # Disagreement is not evidence for a directional update. Repeat without early exit.
            return self(delta_mu,iteration,full=True)
        return {'samples':np.asarray(traces,dtype=float),'replica_seeds':[r['seed'] for r in summary], 'sample_every_attempts':stride, 'sampling_folder':folder.name}


def execute(job, config_path, out):
    job=Path(job).resolve();config_path=Path(config_path).resolve();out=Path(out).resolve()
    compiled=read_json(job/'config.json'); design=compiled['design']; raw=read_json(config_path)
    resources=compiled.get('job',{})
    expected=int(resources.get('nodes',1))*int(resources.get('mpi_processes_per_node',1))
    comm=None
    if expected>1:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
        require(comm.Get_size()==expected,'MPI rank count does not match exported job.')
    else:
        for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE','MV2_COMM_WORLD_SIZE'):
            require(not os.environ.get(k,'').isdigit() or int(os.environ[k])<=1,'Expected a single MPI process.')
    rank=comm.Get_rank() if comm is not None else 0
    require(isinstance(raw,dict),'Calibration input must be a JSON object.')
    metadata=read_json(job/'configuration/metadata.json')
    config=bind_config(raw,design,metadata)
    potential_names=design['potential']['manual']['files']
    require(isinstance(potential_names,list) and potential_names and all(
        isinstance(n,str) and n and Path(n).name==n and n not in ('.','..') and not any(x in n for x in ('\\','\n','\r'))
        for n in potential_names),'Invalid potential filenames in job metadata.')
    potential_paths=[job/'potentials'/n for n in potential_names]
    refs=[job/'configuration/structure.data',job/'configuration/metadata.json',job/'config.json',
          job/'sims_file/initialize.in',job/'sims_file/potential.mod',*potential_paths]
    fingerprints={str(f.relative_to(job)):digest(f) for f in refs}
    old_cwd=Path.cwd()
    temporary=None
    os.chdir(job)
    try:
        if rank==0:
            out.mkdir(parents=True,exist_ok=False)
            atomic_json(out/'calibration-config.json',config)
            temporary=tempfile.TemporaryDirectory(prefix='.simsforge-relaxation-',dir=job)
            work=Path(temporary.name).relative_to(job)
        else:
            work=None
        if comm is not None:
            work=comm.bcast(work,root=0)
        if (job/'configuration/initial-relaxation.json').is_file():
            from .study_prepare import verify_prepared_copy
            relaxation=verify_prepared_copy(job,compiled)
            cell=relaxation['cell'];active_count=cell['active_atom_count']
            initialize=Path('configuration/relaxed-initialize.in')
            if rank==0:
                for name in ('relaxed.data','relaxation.log'):
                    shutil.copyfile(job/'configuration'/name,out/name)
                atomic_json(out/'relaxation.json',relaxation)
            if comm is not None: comm.Barrier()
        else:
            initialize,active_count,cell,relaxation=prepare_relaxed_bulk(config,work,out,comm)
        config['active_atom_count']=active_count
        configure_statistics_sampling(config,active_count)
        config.update(statistical_policy=POLICY,min_effective_samples_per_chain=MIN_ESS,max_rank_split_rhat=MAX_RHAT,uncertainty_z=config.get('uncertainty_z',2.0))
        config['initial_delta_mu_eV'],initial_guess=choose_initial_mu(config,initialize,fingerprints,comm)
        config['initial_guess']=initial_guess
        if rank==0:
            print('Initial Δμ seed: '+initial_guess['method']+' '+str(config['initial_delta_mu_eV']),flush=True)
            atomic_json(out/'calibration-config.json',config)
            atomic_json(out/'bulk-provenance.json',{'ensemble':'frozen_bulk_fixed_volume_SGC','cell':cell,
                        'input_sha256':fingerprints,'initial_relaxation':relaxation})
        if comm is not None: comm.Barrier()
        def progress(record):
            with (out/'iteration-trace.jsonl').open('a',encoding='utf-8') as fh:
                fh.write(json.dumps(record,allow_nan=False)+'\n')
            decision=record.get('decision',record.get('status','evaluated'))
            guarded=record.get('max_error_with_uncertainty')
            note=f' (worst guarded error {100*guarded:.2f} percentage points)' if guarded is not None else ''
            print(f"calibration iteration {record.get('iteration','?')}: {decision}{note}",flush=True)
        provider=BulkSampler(config,out,active_count,comm,initialize)
        if rank!=0:
            while True:
                task=comm.bcast(None,root=0)
                if task is None: break
                provider(*task)
            return comm.bcast(None,root=0)
        def sample(mu,iteration):
            if comm is not None: comm.bcast((mu,iteration),root=0)
            return provider(mu,iteration)
        result=calibrate(config,sample,on_iteration=progress)
        if comm is not None: comm.bcast(None,root=0)
        require(all(digest(f)==fingerprints[str(f.relative_to(job))] for f in refs),'A bulk input changed during calibration.')
        result['calibration_type']='fixed_volume_frozen_bulk_SGC'
        result['initial_guess']=initial_guess
        result['energy_model']={**(compiled.get('energy_model') or {}),'initial_relaxation_policy':'isotropic_zero_pressure_cg.v1'}
        result['configuration']={k:metadata.get(k) for k in ('geometry','parent','lattice_parameter')}
        result['cell']=cell
        result['initial_relaxation']=relaxation
        result['mpi_ranks']=expected
        result['move_families']=['canonical','sgc'] if 'swap_types' in config else ['sgc']
        result['element_by_type']=config['element_by_type']
        result['temperature_K']=config['temperature_K']
        result['input_sha256']=fingerprints
        result['composition_tolerance']=config['composition_tolerance']
        result['sample_every_attempts']=config['sampling']['sample_every_attempts']
        if result['status']=='converged':
            result['designer_parameters']={k:result[k] if k=='delta_mu_eV' else config[k]
                for k in ['active_types','reference_type','temperature_K','delta_mu_eV']}
            # Element-keyed form supports different LAMMPS type numbers in a bicrystal job.
            result['delta_mu_by_element_eV']={config['element_by_type'][str(t)]:result['delta_mu_eV'][str(t)] for t in config['active_types']}
        else:
            result['candidate_delta_mu_eV']=result.get('delta_mu_eV')
            result['delta_mu_eV']=None
        atomic_json(out/'calibration.json',result)
        print(f"Calibration result: {result['status']}",flush=True)
        code=0 if result['status']=='converged' else 2
        if comm is not None: comm.bcast(code,root=0)
        return code
    finally:
        os.chdir(old_cwd)
        if temporary is not None: temporary.cleanup()


def cli(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--job',default='.',help='extracted Simulation Designer job directory')
    parser.add_argument('--config',required=True,help='SGC target/run configuration JSON')
    parser.add_argument('--out',required=True,help='new calibration results directory')
    args=parser.parse_args(argv)
    try:
        return execute(args.job,args.config,args.out)
    except Exception as e:
        print('Calibration input or LAMMPS error: '+str(e),file=sys.stderr)
        if any(os.environ.get(k,'').isdigit() and int(os.environ[k])>1 for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE','MV2_COMM_WORLD_SIZE')):
            from mpi4py import MPI
            MPI.COMM_WORLD.Abort(1)
        return 1


if __name__ == "__main__":
    raise SystemExit(cli())
