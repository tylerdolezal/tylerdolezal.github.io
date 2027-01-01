"""Execute the ordered native & MC steps in one LAMMPS instance."""
import json
import os
from pathlib import Path
import re
import sys
import traceback

THERMO = ('thermo_style custom step atoms temp pe ke etotal v_dl_pepa v_dl_etpa '
          'press pxx pyy pzz pxy pxz pyz vol lx ly lz')
FORMAT = 'thermo_modify norm no flush yes lost error format float %.12g'
KINDS = {'canonical_swap', 'fixed_site_gcmc', 'sgc_transmute', 'hybrid_sgc_gcmc', 'hybrid_c_gcmc', 'hybrid_c_sgc', 'hybrid_c_sgc_gcmc'}


def sgc_element_metadata(stage, design):
    """Recover chemical labels from the same mapping used to export the potential."""
    manual = (design.get('potential') or {}).get('manual') or {}
    mapping = manual.get('atom_type_mapping')
    kind = stage.get('kind')
    active = stage.get('swap_types') if kind in ('canonical_swap','hybrid_c_gcmc') else stage.get('active_types')
    if kind == 'fixed_site_gcmc':
        active = [stage.get('interstitial_type')]
    if not isinstance(mapping, list) or not isinstance(active, list) or not active:
        return {}
    if any(type(t) is not int or not 1 <= t <= len(mapping) for t in active):
        return {}
    active = active.copy()
    if stage.get('kind') in ('hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc'):
        interstitial = stage.get('interstitial_type')
        if type(interstitial) is not int or not 1 <= interstitial <= len(mapping) or interstitial in active:
            return {}
        active.append(interstitial)
    labels = [mapping[t - 1] for t in active]
    if any(not isinstance(e, str) or not re.fullmatch(r'[A-Z][a-z]?', e) for e in labels):
        return {}
    if kind not in ('canonical_swap','fixed_site_gcmc') and len(set(labels)) != len(active):
        return {}
    return {'element_by_type': dict(zip(map(str, active), labels))}


def main():
    root = Path(__file__).resolve().parents[1]  # mc/execute_plan.py
    os.chdir(root)
    plan = json.loads(Path('sims_file/mc_plan.json').read_text(encoding='utf-8'))
    config = json.loads(Path('config.json').read_text(encoding='utf-8'))
    job = config['job']
    if plan.get('schema') != 'simsforge.mc-plan.v1' or not plan.get('stages'):
        raise RuntimeError('Invalid compiled Monte Carlo plan.')
    expected=int(job.get('nodes',1))*int(job.get('mpi_processes_per_node',1))
    comm=None
    rank=0
    if expected==1 and any(int(os.environ.get(k,'1'))>1 for k in ('OMPI_COMM_WORLD_SIZE','PMI_SIZE','PMIX_SIZE') if os.environ.get(k,'1').isdigit()):
        raise RuntimeError('Single-rank job launched with multiple MPI ranks.')
    if expected>1:
        from mpi4py import MPI
        comm=MPI.COMM_WORLD
        rank=comm.Get_rank()
        if comm.Get_size()!=expected:
            raise RuntimeError('MPI rank count does not match job allocation.')
    stages = plan['stages']
    gc_kinds = {'fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc'}
    for s in stages:
        mode = s.get('gc_sampling','static')
        if mode not in ('static','relaxation-assisted'):
            raise RuntimeError('Unknown GC sampling mode.')
        if mode=='relaxation-assisted' or s.get('bulk_reference'):
            if s['kind'] not in gc_kinds:
                raise RuntimeError('Relaxation-assisted sampling and bulk reference require a GC stage.')
            if mode=='relaxation-assisted':
                meta=json.loads(Path('configuration/metadata.json').read_text())
                if len(stages)!=1 or meta.get('frozen_atom_ids') or (meta.get('mechanical') or {}).get('enabled'):
                    raise RuntimeError('Relaxation-assisted GC requires a standalone stage without fixed atoms.')
    study_file = Path('configuration/research-study.json')
    study = json.loads(study_file.read_text(encoding='utf-8')) if study_file.is_file() else {}
    objective = study.get('objective') or {}
    geometry_file = Path('configuration/metadata.json')
    geometry = json.loads(geometry_file.read_text(encoding='utf-8')) if geometry_file.is_file() else {}
    mapping = (((config.get('design') or {}).get('potential') or {}).get('manual') or {}).get('atom_type_mapping')
    csro_elements = dict(enumerate(mapping,1)) if isinstance(mapping,list) else {}
    if objective.get('id') == 'csro':
        if (study.get('schema') != 'simsforge.research-study.v1'
                or stages[-1].get('id') != objective.get('stageId')
                or stages[-1].get('kind') != 'canonical_swap'
                or any(s.get('kind') != 'lammps_input' or not s.get('file','').endswith('_minimize.in') for s in stages[:-1])):
            raise RuntimeError('CSRO study does not match the supported frozen-bulk canonical protocol.')
    if not all(re.fullmatch(r'[0-9]{3,}', s.get('id','')) for s in stages):
        raise RuntimeError('Unsafe stage ID.')
    if not any(s.get('kind') in KINDS for s in stages):
        raise RuntimeError('No compiled Monte Carlo stages.')
    fixed=[i for i,s in enumerate(stages) if s.get('kind') in ('fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc')]
    if any(s.get('kind') in ('hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc') for s in stages) and fixed != [0]:
        raise RuntimeError('The hybrid MC stage must be first and the only fixed-site GC stage.')
    results = Path('results')
    results.mkdir(exist_ok=True)
    for s in stages:
        if s.get('kind') in KINDS and (results/('mc_'+s['id'])).exists():
            raise RuntimeError('Archive previous results or start from a fresh extraction before rerunning.')
    os.environ['OMP_NUM_THREADS'] = str(job.get('threads_per_process', 1))
    try:
        from lammps import lammps
        from mc.engine import run_stage
    except (ImportError, OSError) as error:
        raise RuntimeError('Install a compatible LAMMPS Python module with its shared library and NumPy; the lmp executable alone is not enough.') from error
    for stage in stages:
        if stage.get('bulk_reference'):
            from mc.gc_reference import prepared_evidence, condition_report, write_atomic
            payload=None
            if rank==0:
                try:
                    report=condition_report(prepared_evidence(root,stage,config['design']),stage)
                    write_atomic(results/('gc_reference_'+stage['id']+'.json'),report)
                    payload=(report,None)
                except Exception as error:
                    payload=(None,str(error))
            report,error=comm.bcast(payload,root=0) if comm is not None else payload
            if error:raise RuntimeError(error)
            stage['mu_eV']=report['mu_eV']
            stage['reservoir_reference']=report
    if comm is not None: comm.Barrier()
    # Every generated native stage has its own log. Do not write a duplicate
    # LAMMPS screen transcript of every zero-step MC energy evaluation.
    from mc.retention import MCLog, ScientificDiagnostics
    lmp = lammps(**({'comm':comm} if comm is not None else {}),cmdargs=['-screen','none','-log','results/initialize.log'])
    def progress(message):
        if rank==0:
            print(message, flush=True)
            with (results/'execution.log').open('a',encoding='utf-8') as f:
                f.write(message+'\n')
    progress('SimsForge execution: scientific MC output retains warnings/errors, exact compact state history and configured observable intervals.')
    run_log = []
    try:
        if lmp.extract_setting('world_size') != expected:
            raise RuntimeError('Unexpected LAMMPS rank count.')
        if Path('configuration/initial-relaxation.json').is_file():
            from mc.study_prepare import verify_prepared_copy
            verify_prepared_copy(root,config)
            lmp.file('configuration/relaxed-initialize.in')
        else:
            lmp.file('sims_file/initialize.in')
        lmp.file('sims_file/potential.mod')
        for stage in stages:
            id_ = stage['id']; kind = stage.get('kind')
            progress(f'SimsForge stage {id_}: {kind}')
            if kind == 'lammps_input':
                file = stage.get('file','')
                if not re.fullmatch(r'sims_file/'+id_+r'_[a-z_]+\.in', file):
                    raise RuntimeError('Unsafe compiled LAMMPS step path.')
                lmp.file(file)
            elif kind in KINDS:
                dest = results/('mc_'+id_)
                spec = {**stage, 'trace_format':stage.get('trace_format','scientific'), 'observables_every':stage.get('observables_every',100)}
                element_data=sgc_element_metadata(stage, config.get('design') or {})
                if kind in ('hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc_gcmc') and not element_data:
                    raise RuntimeError('The hybrid job needs distinct potential element names for the substitutional pool and GC interstitial.')
                if stage.get('element_by_type') and stage['element_by_type'] != element_data.get('element_by_type'):
                    raise RuntimeError('Compiled MC species disagree with the configured atom-type mapping. Recompile the simulation.')
                spec = {**spec, **element_data, 'csro_geometry':geometry, 'csro_elements':csro_elements}
                if objective.get('id') == 'csro' and objective.get('stageId') == id_:
                    system=study.get('system') or {}
                    spec={**spec,'csro':{**objective,'parent':system.get('parent'),
                          'latticeParameterA':system.get('latticeParameterA'),'output':str(results/'csro.csv')}}
                diagnostic = None
                if spec['trace_format']=='scientific':
                    diagnostic = ScientificDiagnostics(lmp,results/('mc_diagnostics_'+id_+'.log'),comm,rank,progress)
                else:
                    lmp.command('log results/mc_engine_'+id_+'.log')
                    if spec['trace_format']=='gzip':
                        diagnostic = MCLog(lmp,results/('mc_engine_'+id_+'.log'),comm,rank,progress)
                try:
                    run_stage(lmp,spec,dest,comm=comm,rotate_log=diagnostic.rotate if diagnostic else None)
                except BaseException:
                    # For serial failures, flush the diagnostic stream before
                    # closing LAMMPS. For MPI, the outer handler aborts the job.
                    if comm is None and isinstance(diagnostic,ScientificDiagnostics):
                        diagnostic.rotate(final=True)
                    raise
                lmp.file('sims_file/mc_checkpoint_'+id_+'.in')
                lmp.command(THERMO)
                lmp.command(FORMAT)
                # The compiler explicitly redraws velocities before the next MD
                # step after any MC operation (including sparse GCMC atom IDs).
                # Close and combine diagnostic parts only after success.
                # Failed stages retain already-closed parts and the active log.
                if diagnostic: diagnostic.rotate(final=True)
                else: lmp.command('log none')
                progress(f'SimsForge MC stage {id_} complete: {stage["attempts"]} attempts')
                run_log.append({'id':id_,'kind':kind,'summary':str(dest/'summary.json'),
                    'attempts':stage['attempts'],
                    **({'stage_end_restart':str(dest/'end.restart')} if spec.get('checkpoint_end',spec['trace_format']!='scientific') else {}),
                    'stage_end_structure':str(results/'final.data' if spec.get('final_structure_only') else dest/'end.data')})
            else:
                raise RuntimeError(f'Unknown compiled stage: {kind!r}')
        lmp.file('sims_file/postprocess.in')
        progress('SimsForge execution complete.')
        if rank==0: (results/'mc_run.json').write_text(json.dumps({'schema':'simsforge.mc-run.v1',
            'status':'complete','mc_steps':run_log}, indent=2)+'\n',encoding='utf-8')
    except BaseException:
        if comm is not None: comm.Abort(1)
        raise
    finally:
        lmp.close()
    return 0


def cli():
    try:
        return main()
    except Exception as error:
        print('SimsForge error: '+str(error),file=sys.stderr)
        out = Path(__file__).resolve().parents[1]/'results'
        out.mkdir(exist_ok=True)
        with (out/'python_error.log').open('a',encoding='utf-8') as f:
            traceback.print_exc(file=f)
        return 1
