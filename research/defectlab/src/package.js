/* ZIP32, stored entries: no third-party dependencies. */
(function(root){
const enc=new TextEncoder(), table=Uint32Array.from({length:256},(_,i)=>{for(let j=0;j<8;j++)i=i&1?0xedb88320^(i>>>1):i>>>1;return i>>>0});
function crc(a){let c=0xffffffff;for(const b of a)c=table[(c^b)&255]^(c>>>8);return (c^0xffffffff)>>>0;}
async function zip(entries){let parts=[],central=[],offset=0,cs=0;const seen=new Set();for(const [name,value] of entries){if(seen.has(name)||name.split('/').some(x=>x==='..'||x==='.')||name.startsWith('/'))throw Error('Unsafe or duplicate ZIP path');seen.add(name);const n=enc.encode(name),a=typeof value==='string'?enc.encode(value):new Uint8Array(await value.arrayBuffer());if(a.length+offset+30+n.length>0xffffffff)throw Error('ZIP32 size limit exceeded');const c=crc(a),h=new Uint8Array(30+n.length),v=new DataView(h.buffer);v.setUint32(0,0x04034b50,true);v.setUint16(4,20,true);v.setUint16(6,2048,true);v.setUint16(12,33,true);v.setUint32(14,c,true);v.setUint32(18,a.length,true);v.setUint32(22,a.length,true);v.setUint16(26,n.length,true);h.set(n,30);parts.push(h,a);const d=new Uint8Array(46+n.length),w=new DataView(d.buffer);w.setUint32(0,0x02014b50,true);w.setUint16(4,0x0314,true);w.setUint32(38,((name.endsWith("/")?0o40755:name.endsWith(".sh")?0o100755:0o100644)<<16)>>>0,true);w.setUint16(6,20,true);w.setUint16(8,2048,true);w.setUint16(14,33,true);w.setUint32(16,c,true);w.setUint32(20,a.length,true);w.setUint32(24,a.length,true);w.setUint16(28,n.length,true);w.setUint32(42,offset,true);d.set(n,46);central.push(d);cs+=d.length;offset+=h.length+a.length;}if(entries.length>65535||offset+cs+22>0xffffffff)throw Error('ZIP32 limit exceeded');const e=new Uint8Array(22),v=new DataView(e.buffer);v.setUint32(0,0x06054b50,true);v.setUint16(8,entries.length,true);v.setUint16(10,entries.length,true);v.setUint32(12,cs,true);v.setUint32(16,offset,true);return new Blob([...parts,...central,e],{type:'application/zip'});}
function newExportId(){
 if(root.crypto?.randomUUID)return root.crypto.randomUUID();
 if(root.crypto?.getRandomValues)return Array.from(root.crypto.getRandomValues(new Uint8Array(16)),n=>n.toString(16).padStart(2,'0')).join('');
 if(typeof module!=='undefined')return require('node:crypto').randomUUID();
 throw Error('Secure export ID generation is unavailable.');
}
const pythonKinds=new Set(['canonical_swap','fixed_site_gcmc','sgc_transmute','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc']);
function replicaEligible(p){
 const protocol=p?.design?.protocol;
 return !p?.quickStart&&typeof p?.compiled?.files?.['mc_plan.json']==='string'&&
  Array.isArray(protocol)&&protocol.some(s=>pythonKinds.has(s.kind))&&
  protocol.every(s=>pythonKinds.has(s.kind)||['minimization','dynamics','equilibration','annealing','relaxation','loading'].includes(s.kind));
}
function studyError(p){
 if(!p?.studySettings)return '';
 const {replicas,intent}=p.studySettings;
 if(!Number.isSafeInteger(replicas)||replicas<1||replicas>20)return 'Set independent replicas to a whole number from 1 to 20.';
 if(p.quickStart)return 'Independent research study settings are available in Custom Build only.';
 if(replicas>1&&!replicaEligible(p))return 'Independent replicas currently support protocols containing Python Monte Carlo. Use one replica for native-only MD or NEB.';
 if(intent==='csro'&&!replicaEligible(p))return 'CSRO sampling requires a supported canonical Monte Carlo research protocol.';
 const rs=root.SFResearchStudy??(typeof module!=='undefined'?require('./research-study.js'):null);
 return rs?.validate?.(p)?.join(' ')??'';
}
async function build(p,c,submit,execute,exportId,nebRunner,configureSource,bootstrapSource){if(!p?.data||!p.design||!p.compiled?.files?.['main.in']||!p.compiled?.files?.['postprocess.in']||p.compiled.schema_version!==5)throw Error('Return to Simulation Designer and regenerate inputs for this version.');const files=p.compiled.files, names=p.design.potential.manual.files, usesMC=typeof files['mc_plan.json']==='string'; if(!names.every(n=>p.potentialFiles.some(f=>f.name===n&&f.size)))throw Error('Missing potential files');const entries=[],add=(n,v)=>entries.push([c.job_name+'/'+n,v]),json=v=>JSON.stringify(v,null,2)+'\n';
 const mcPlan=usesMC?JSON.parse(files['mc_plan.json']):null,mcStages=mcPlan?.stages?.filter(s=>pythonKinds.has(s.kind))??[];
 if(usesMC&&(!mcStages.length||mcStages.some(s=>typeof s.checkpoint_end!=='boolean'||!['scientific','gzip','csv'].includes(s.trace_format))))throw Error('Return to Simulation Designer and recompile to apply Scientific data management.');
 if(p.energyComparison){
  const e=p.energyComparison, cs=e.cases;
  if(e.manifest?.schema!=='simsforge.energy-comparison.v1'||!Array.isArray(cs)||cs.length<2||cs.length>80||cs.length!==e.manifest.cases?.length||p.studySettings||usesMC)throw Error('Invalid energy comparison. Return to the designer.');
  add('configuration/energy-comparison.json',json(e.manifest));
  for(const [i,caseData] of cs.entries()){
   const id='C'+String(i+1).padStart(3,'0');
   if(caseData.id!==id||e.manifest.cases[i].id!==id||!caseData.data?.size||!files['comparison_'+id+'.in'])throw Error('Missing comparison configuration or input.');
   add('configuration/comparison/'+id+'.data',caseData.data);
  }
 }
 if(p.projectStage){add('configuration/project-stage.json',json(p.projectStage));add('results/project-stage.json',json(p.projectStage));}const studyProblem=studyError(p);
 if(studyProblem)throw Error(studyProblem);
 const plannedReplicas=!!p.studySettings&&replicaEligible(p);
 const sgc=root.SFSGCStudy??(typeof module!=='undefined'?require('./sgc-study.js'):null);
 const matrix=sgc?.make(p.design,p.metadata,p.studySettings);
 const knowledge=root.SFKnowledge??(typeof module!=='undefined'?require('./knowledge.js'):null);
 const energy_model=await knowledge.identify(p);
 if(matrix?.initial_relaxation_policy)energy_model.initial_relaxation_policy=matrix.initial_relaxation_policy;
 let knowledgeRecords=[];
 if(matrix?.mode==='calibrate'||matrix?.discovery_mode==='guided')try{knowledgeRecords=await knowledge.all()}catch(e){if(matrix.discovery_mode==='guided')throw Error('Knowledge Library unavailable: '+e.message);console.warn('Knowledge Library unavailable; using physical initial guess.',e.message)}
 if(matrix?.discovery_mode==='guided')sgc.resolveGuided(matrix,knowledgeRecords,energy_model,knowledge);
 if(matrix){
  if(!plannedReplicas)throw Error('Recompile the SGC study before exporting.');
  const rs=root.SFResearchStudy??(typeof module!=='undefined'?require('./research-study.js'):null);
  const baseId=exportId??newExportId(), maxSeed=2147483646;
  matrix.exportId=baseId;
  for(const [i,cond] of matrix.conditions.entries()){
   const conditionDesign=structuredClone(p.design),stage=conditionDesign.protocol[Number(matrix.stageId)-1];
   stage.temperature_K=cond.temperature_K;
   if(matrix.mode==='known')stage.delta_mu_eV=cond.delta_mu_eV??Object.fromEntries(stage.active_types.map(t=>[t,0]));
   const settings={...p.studySettings,seed:1+((p.studySettings.seed-1+i*matrix.replicas*7919)%maxSeed)};
   if(cond.calibration){cond.calibration.sampling.seed=settings.seed;if(cond.calibration.initial_guess_mode==='auto'){const hint=knowledge.seedFor(knowledgeRecords,energy_model,cond);if(hint)cond.calibration.knowledge_seed=hint;}}
   else {
    cond.researchStudy={...rs.create({...p,design:conditionDesign,studySettings:settings},baseId+'-'+cond.id),energy_model};
    if(cond.discovery)cond.researchStudy.discovery=cond.discovery;
    if(cond.initialization)cond.researchStudy.initialization=cond.initialization;
    if(matrix.discovery_mode==='probe'){delete cond.researchStudy.protocol[Number(matrix.stageId)-1].deltaMuEV;delete stage.delta_mu_eV;}
   }
   add('results/conditions/'+cond.id+'/condition.json',json({schema:'simsforge.sgc-condition.v1',mode:matrix.mode,id:cond.id,temperature_K:cond.temperature_K,delta_mu_eV:cond.delta_mu_eV,target_fractions:cond.target_fractions,calibration:cond.calibration,discovery:cond.discovery,initialization:cond.initialization}));
   if(matrix.mode==='known'){
    add('results/conditions/'+cond.id+'/research-study.json',json(cond.researchStudy));
    add('results/conditions/'+cond.id+'/metadata.json',json({schema:'simsforge.results.v1',...(p.projectStage?{projectStage:p.projectStage}:{}),exportId:cond.researchStudy.exportId,design:conditionDesign,configuration:p.metadata??{},energy_model,replicas:matrix.replicas}));
   }
  }
  const presets=root.SFWorkflowPresets??(typeof module!=='undefined'?require('./workflow-presets.js'):null);
  const workflow=presets?.manifest(p.design,matrix,baseId);
  if(workflow){matrix.workflow=workflow;add('configuration/workflow.json',json(workflow));add('results/workflow.json',json(workflow));}
  add('configuration/sgc-study.json',json(matrix));add('results/sgc-study.json',json(matrix));
 }
 if(p.studySettings&&!matrix){
  const rs=root.SFResearchStudy??(typeof module!=='undefined'?require('./research-study.js'):null);
  if(!rs?.create)throw Error('Research study metadata is missing. Reload Job Builder.');
  const metadata=json({...rs.create(p,exportId??newExportId()),energy_model});
  add('configuration/research-study.json',metadata);
  add('results/research-study.json',metadata);
 }
 if(!matrix)add('results/metadata.json',json({schema:'simsforge.results.v1',...(p.projectStage?{projectStage:p.projectStage}:{}),exportId:exportId??null,design:p.design,configuration:p.metadata??{},energy_model,neb_plan:files['neb_plan.json']?JSON.parse(files['neb_plan.json']):undefined,replicas:p.studySettings?.replicas??1}));add('configuration/structure.data',p.data);add('configuration/metadata.json',json(p.metadata??{}));for(const f of p.potentialFiles){if(!/^[\w.+-]+$/.test(f.name)||['.','..'].includes(f.name))throw Error('Unsafe potential filename');add('potentials/'+f.name,f);}for(const [n,v] of Object.entries(files)){if(!/^[\w.-]+$/.test(n)||typeof v!=='string'||/\{\{/.test(v))throw Error('Invalid compiled input');add('sims_file/'+n,v);}add('config.json',json({schema_version:1,simsforge_version:"0.21.18",job:c,design:p.design,energy_model}));if(usesMC){
 if(p.quickStart)throw Error('Python Monte Carlo export is available in Custom Build only.');

 const pure=root.SimsForgeMCPython??(typeof module!=='undefined'?require('./mc-python-assets.js'):null);
 if(!pure?.['engine.py']||!pure?.['execute_plan.py'])throw Error('Python Monte Carlo runner is missing. Reload Job Builder.');
 for(const [n,v] of Object.entries(pure)){
  if(n==='replica_runner.py'&&!plannedReplicas)continue;
  if(n==='analysis_archive.py')continue;
  if(!/^[a-z_][a-z_0-9]*\.py$/.test(n)||typeof v!=='string')throw Error('Unsafe Python module.');
  add('mc/'+n,v);
 }

 if(pure['calibration.py']&&pure['calibration_runner.py'])add('calibrate_sgc.py','from mc.calibration_runner import cli\n\nif __name__ == "__main__":\n    raise SystemExit(cli())\n');
 if(plannedReplicas&&!pure['replica_runner.py'])throw Error('The independent-replica runner is missing. Reload Job Builder.');
 add('_execute_impl.py','from mc.'+(matrix?'condition_runner':plannedReplicas?'replica_runner':'launcher')+' import cli\n\nif __name__ == "__main__":\n    raise SystemExit(cli())\n');
}else add('_execute_impl.py',execute);if(typeof configureSource!=='string'||!configureSource.trim())throw Error('System configuration runtime missing');add('configure.py',configureSource);add('execute.py',`import sys
from configure import check
import subprocess
from pathlib import Path
if __name__ == '__main__':
    if '--check' in sys.argv[1:]:
        sys.exit(0 if check(False)['ok'] else 1)
    if not check(True)['ok']:
        sys.exit(2)
    sys.exit(subprocess.call([sys.executable, str(Path(__file__).resolve().with_name('_execute_impl.py')), *sys.argv[1:]]))
`);if(c.environment==='hpc'){
 if(!['slurm','pbs'].includes(c.scheduler))throw Error('Unsupported preparation scheduler.');
 if(typeof bootstrapSource!=='string'||!bootstrapSource.trim())throw Error('System bootstrap runtime missing');
 add('bootstrap.sh',bootstrapSource);
 add('site-setup.sh',c.system_profile?'source "$HOME/.simsforge/profiles/'+c.system_profile+'/environment.sh"\n':(c.environment_setup||'')+'\n');
 const energyArray=!!p.energyComparison&&c.replica_execution==='array';
 const sharedRelax=!!matrix?.initial_relaxation_policy&&c.replica_execution==='array';
 add('logging/','');
 const prepare=submit.split('\n').filter(line=>!/^#SBATCH --(?:array|output|error)=|^#PBS -J /.test(line)).map(line=>{
  if(/^#SBATCH --time=/.test(line))return '#SBATCH --time=02:00:00\n#SBATCH --output=logging/slurm-%j.out';
  if(/^#PBS -l walltime=/.test(line))return '#PBS -l walltime=02:00:00';
  if(line.startsWith('python3 execute.py'))return 'source ./bootstrap.sh\nsf_init_modules || true\nsource ./site-setup.sh\nsf_bootstrap_python\npython3 configure.py --prepare-runtime\nsource ./.simsforge-runtime.env'+(sharedRelax?'\npython3 execute.py --prepare':'');
  return line;
 }).join('\n');
 if(!prepare.includes('python3 configure.py --prepare-runtime'))throw Error('Cannot construct scheduler preparation script.');
 const production=(c.scheduler==='slurm'?submit.replace(/^#SBATCH --(?:output|error)=.*\n/gm,'').replace(/^#SBATCH --time=.*$/m,line=>line+'\n#SBATCH --output=logging/slurm-'+(c.replica_execution==='array'?'%A_%a':'%j')+'.out'):submit).split('\n').map(line=>line.startsWith('python3 execute.py')?'source ./.simsforge-runtime.env\n'+line:line).join('\n');
 add('prepare.sh',prepare);
 add('production.sh',production);
 const wrapper='#!/bin/bash\nset -eu\ncd "$(dirname "$0")"\nmkdir -p logging\nif [[ -n "${SLURM_JOB_ID:-}${PBS_JOBID:-}" ]]; then echo "Run bash submit.sh on the login node, not through sbatch or qsub." >&2; exit 2; fi\nif (( $# )); then echo "Usage: bash submit.sh" >&2; exit 2; fi\n';
 if(energyArray){
 const aggregation=prepare.split('\n').filter(l=>!/^#SBATCH --(?:gpus-per-node|mem)=/.test(l)).map(l=>/^#SBATCH --nodes=/.test(l)?'#SBATCH --nodes=1':/^#SBATCH --ntasks-per-node=/.test(l)?'#SBATCH --ntasks-per-node=1':/^#SBATCH --cpus-per-task=/.test(l)?'#SBATCH --cpus-per-task=1':/^#PBS -l select=/.test(l)?'#PBS -l select=1:ncpus=1:mpiprocs=1':l).join('\n').split('source ./bootstrap.sh')[0]+'if [[ ! -f .simsforge-runtime.env ]]; then echo "Runtime preparation did not complete." >&2; exit 2; fi\nsource ./.simsforge-runtime.env\npython3 _execute_impl.py --aggregate\n';
 add('aggregate.sh',aggregation);
 add('submit.sh',wrapper+'if [[ -d results/comparisons || -e results/energy-comparison.json ]]; then echo "Archive previous results before submitting." >&2; exit 2; fi\n'+(c.scheduler==='slurm'?'PREP=$(sbatch --parsable prepare.sh)\nPREP=${PREP%%;*}\nTASKS=$(sbatch --parsable --dependency=afterok:"$PREP" production.sh)\nTASKS=${TASKS%%;*}\nsbatch --dependency=afterok:"$PREP",afterany:"$TASKS" aggregate.sh\n':'PREP=$(qsub prepare.sh)\nTASKS=$(qsub -W depend=afterok:"$PREP" production.sh)\nqsub -W depend=afterok:"$PREP",afterany:"$TASKS" aggregate.sh\n'));
 }else add('submit.sh',wrapper+(c.scheduler==='slurm'?
  'PREP=$(sbatch --parsable prepare.sh)\nPREP=${PREP%%;*}\necho "Preparation job: $PREP"\nsbatch --dependency=afterok:"$PREP" production.sh\n':
  'PREP=$(qsub prepare.sh)\necho "Preparation job: $PREP"\nqsub -W depend=afterok:"$PREP" production.sh\n'));

}add('results/','');let guidedNote=usesMC?'\nThis is a Python-orchestrated MPI-capable preview job. Install NumPy, MPI-compatible mpi4py for multiple ranks, and a working LAMMPS Python module with its shared library (the command-line lmp binary alone is not enough). Launch execute.py, not main.in. MC steps share the live LAMMPS state with native steps. MC attempts do not advance MD time; velocities are reinitialized at the first MD step after MC. Scientific is the default: results/mc_NNN contains history.csv.gz (exact accepted-state energy and move decisions, directed composition or occupancy changes), optional interval observables.csv, summary and scientific audits, and an end-of-stage structure (the last MC stage shares final.data; no duplicate end.data). Additional structure snapshots and binary checkpoints are opt-in. Native MC warnings and errors are streamed to a concise diagnostic log; full move proposals and native transcripts are retained only in Full audit or Debug. Full audit uses moves.csv.gz; Debug uses moves.csv. Import results/ directly into the analyzer. No extra packaging step is required and no duplicate analysis archive is created automatically. Fixed-site GCMC retains an immutable catalog, and the imported host must be the exact host used to find those sites. This preview has no in-place restart for mixed protocols. Adaptive calibration studies run calibration automatically. The separate calibrate_sgc.py command also supports standalone bulk calibration from JSON settings.\n':'';
 if(p.energyComparison)guidedNote+='\nEnergy comparison: '+p.energyComparison.cases.length+' structures are minimized independently, '+(c.environment==='hpc'&&c.replica_execution==='array'?'using scheduler arrays followed by aggregation':'sequentially in one allocation')+'. Launch the generated execute.py (or bash submit.sh on HPC), not main.in directly. Each case has its own final.data, energy.csv and logs in results/comparisons/CNNN/. Import the outer results folder; energy-comparison.json and CSV include all case statuses. Only converged cases contribute to raw energy differences. Different atom counts require explicit reservoir chemical potentials to interpret formation or insertion energies. Use a fresh extraction or archive existing comparison results to rerun.\n';
 if(matrix)guidedNote+='\nSGC '+matrix.mode+' study: '+matrix.conditions.length+' condition(s), '+matrix.replicas+' independent sampling replicas per condition. Results are isolated in results/conditions/CNNN/. For prescribed and discovery sweeps, open the outer results folder to compare conditions. Energy-probe sweeps resolve the actual signed Δμ on the compute system; the probe report is retained per replica. Knowledge-guided sweeps explicitly record the compatible observations used to interpolate the range. Eligible bulk studies automatically perform one shared zero-pressure isotropic CG relaxation before all probes or MC; results/preparation retains the relaxed structure and provenance. All subsequent conditions and replicas use the same fixed coordinates and volume. Inspect calibration/calibration.json for composition convergence; nonconvergence never supplies a usable Δμ. HPC job arrays assign one known-Δμ replica or one whole adaptive calibration condition per allocation.\n';
 else if(plannedReplicas)guidedNote+='\nThis study runs '+p.studySettings.replicas+' independent replica(s) '+(c.replica_execution==='array'?'via scheduler job array':'sequentially')+' using the configured MPI ranks per replica. Every replica reloads the original structure and uses its own recorded seed. Its output is under results/replicas/RNN/. Open the outer results/ folder once to compare the whole study. replica-status.json records progress and failures; a failed replica is not part of completed-run statistics. Allow wall time for all replicas and use a fresh extraction to rerun.\n';
 if(typeof files['neb_plan.json']==='string'){
 const n=p.design.protocol[0]?.images;
 if(!Number.isSafeInteger(n)||n<3||n>33||p.design.protocol.length!==1||p.quickStart||usesMC||
    (c.nodes??1)*(c.mpi_processes_per_node??1)!==n||!c.launch_command.endsWith(' -partition '+n+'x1 -in sims_file/main.in')||
    typeof nebRunner!=='string'||!nebRunner.trim())throw Error('NEB needs its reporting module and exactly one MPI rank per image.');
 add('neb_report.py',nebRunner);
 const nebPlan=JSON.parse(files['neb_plan.json']);
 if(nebPlan.schema==='simsforge.neb-batch.v1'){
  if(nebPlan.paths.length!==p.nebPaths?.length)throw Error('NEB selection changed. Recompile the batch.');
  add('README.md',`# ${c.job_name}: climbing-image NEB batch

This archive contains ${nebPlan.paths.length} trial paths from one host. Each path uses the same potential, box and NEB settings, including ${n} images (one MPI rank per image). Paths run sequentially and reuse those MPI ranks. Size scheduler wall time and disk space for the entire batch.

Extract the archive and run \`python3 execute.py\` locally (\`python execute.py\` on Windows), or submit \`submit.sh\` on your cluster. Requires Python 3 and MPI-enabled LAMMPS Python wrapper with REPLICA and compatible mpi4py. Do not launch main.in directly; the runner selects each path and keeps its outputs separate.

Open **one** results/ folder in simsForge → Analyze Results. The manifest results/neb-batch.json tracks all requested paths, including failed or unfinished paths, and each path's directory contains its logs, available image snapshots and energy profile. Force-nonconverged profiles are not verified barriers. The runner continues after individual failures and exits nonzero unless all paths pass the NEB checks. Archive or empty results/ before launching again. Check endpoints and the final mechanism before interpreting potential-energy barriers.
`);
  return zip(entries);
 }
 add('README.md',`# ${c.job_name}: climbing-image NEB

Extract the archive and run \`python3 execute.py\` locally (\`python execute.py\` on Windows), or submit \`submit.sh\` on your cluster. Requires Python 3 and MPI-enabled LAMMPS Python wrapper with REPLICA and compatible mpi4py. The job uses ${n} MPI ranks and one rank per image, including endpoints.

The endpoint replicas first relax independently. LAMMPS then runs an elastic band and a climbing-image phase. The box is fixed, and free axes are padded by 5 Å on both sides. All atoms can relax; no mechanical grips or external fields are applied.

Read results/neb_summary.json first. The CSV is a candidate energy profile, even on nonconvergence. Reported forward and reverse barriers are potential-energy differences, not diffusion coefficients or free energies. A nonzero exit code or a nonconverged report is not a verified barrier. Inspect the final images to confirm the intended mechanism and the endpoints are the intended metastable states. Use a new directory (or archive/remove results) for a rerun.

Outputs: results/neb_profile.csv, results/neb_summary.json, results/neb_image_N.data, endpoint dumps, and LAMMPS execution/partition logs. Open this results folder in simsForge → Analyze Results to inspect the energy profile, convergence and any verified barriers.
`);
 return zip(entries);
}
if(p.quickStart){
 const qs=root.QuickStart;
 if(!qs?.validateProject||!qs?.validateDesign)throw Error('Quick Start metadata validation is unavailable.');
 const errors=qs.validateDesign(p.quickStart,p.design,p.metadata);
 if(errors.length)throw Error('Quick Start export no longer matches its plan: '+errors.join(' '));
 for(const required of p.quickStart.analysis.requiredFiles){
  if(!Object.values(files).some(code=>code.split(/\r?\n/).some(line=>line.trim()==='log results/'+required)))throw Error('Missing compiled log for Quick Start analysis: '+required);
 }
 exportId??=newExportId();
 if(typeof exportId!=='string'||!/^[a-zA-Z0-9_-]{1,120}$/.test(exportId))throw Error('Invalid Quick Start export ID.');
 const manifest=json({...p.quickStart,exportMetadata:{exportId,
  platformVersion:'0.16.0',units:'metal',jobName:c.job_name,
  configuration:{atomCount:p.design.structure.atom_count,geometry:p.metadata?.geometry,boundary:p.design.structure.boundary},
  potential:{pairStyle:p.design.potential.manual.pair_style,files:names,atomTypeMapping:p.design.potential.manual.atom_type_mapping}
 }});
 add('configuration/'+qs.MANIFEST_NAME,manifest);
 add('results/'+qs.MANIFEST_NAME,manifest);
 guidedNote='\nFor guided analysis, keep the project manifest in results/ and import that folder in simsForge → Analyze Results. The manifest is present before execution; its presence does not mean the simulation finished.\n';
}add('README.md',`# ${c.job_name}\n\nGenerated by simsForge v0.21.18.\n\nExtract the archive and open a terminal in this directory. Requires Python 3 and a compatible LAMMPS installation.\n\n${c.environment==='hpc'?`Run \`${'bash'} submit.sh\` on your HPC login node.`:'Run `python3 execute.py` (or `python execute.py` on Windows).'}\n\nHPC packages run a separate runtime preparation job before production. When no compatible runtime is available, preparation automatically attempts a user-local LAMMPS build. It never modifies a system installation. Automatic builds can be disabled on restricted systems with python3 configure.py --revoke-build. Preparation uses a two-hour allocation; adjust prepare.sh to your site's policy. Verify your launch command and scheduler resources before running. The launch command is trusted user-supplied shell code.\n\n## Simulation results

If configuration/metadata.json includes mechanical boundary preparation, sims_file/mechanical_groups.in defines the upper, lower, grip and mobile groups by atom ID. Stress-controlled grips are integrated with NVE and retain unconstrained y velocities and forces. Applied force uses the face area at the start of each loading stage (lx*lz for periodic x; atomic x span times lz for nonperiodic x), then remains constant. Strain control prescribes grip displacement using reference separation. NPT controls only selected periodic normal axes; pressure includes any box vacuum. Nonperiodic x (m m p) may permit rigid-body rotation. Nonperiodic x/y boundaries use minimum shrink-wrap (m).

Scientific output is written to \`results/\`. SLURM scheduler stdout and stderr share one file per job or array task in \`logging/\`; download results/ directly.${guidedNote}

- \`initialize.log\`: initialization and potential setup.
- \`<stage>_NNN.log\`: thermodynamic log for stages with the Thermodynamics tool, numbered by execution order (e.g. minimize_001.log, equilibrate_002.log, nvt_003.log). Each log records the configured interval (iterations for minimization, timesteps for MD), plus LAMMPS start/end records. Step is cumulative and includes minimization iterations; do not interpret total step as elapsed MD time.
- \`<stage>_NNN.data\`: LAMMPS structure at selected start/end points for stages with the Structure tool, including velocities where available. Useful if the job stops before completing the protocol.
- \`<stage>_NNN.lammpstrj\`: optional sorted atomic trajectory (ID, type, Cartesian position and image flags); generated when the Trajectory tool is attached. The final frame may not coincide with the stage endpoint. Large cells can generate substantial trajectory files.
- \`execution.log\`: native screen output or MC progress; Scientific MC diagnostic logs retain native warnings and errors; Full audit and Debug retain the entire engine output.
- \`diagnostic.log\`: basic records for stages without a Thermodynamics tool.
- \`<stage>_NNN_atoms.lammpstrj\`: optional atom-resolved properties, same units as final atomic output.
- \`<stage>_NNN*.restart\`: optional binary checkpoints.
- \`postprocess.log\`: final evaluation log.
- \`final.data\`: final LAMMPS data file, with force-field coefficients omitted; reuse with the same potential files and commands.
- \`final_summary.csv\`: one row of final thermodynamic values, including global potential, kinetic and total energy (eV and eV/atom), temperature (K), volume (Å³), cell dimensions (Å), pressure tensor (bar) and tensile-positive stress tensor (GPa = -pressure/10000).
- \`final_atoms.lammpstrj\`: one OVITO-readable frame (omitted by Scientific MC-only protocols), sorted by atom ID, including type, positions, image flags, velocities (Å/ps), forces (eV/Å), c_dl_pe (potential energy in eV), c_dl_ke (kinetic energy in eV), and c_dl_stress[1..6].

LAMMPS units metal are used. In atom-resolved output, c_dl_stress[1..6] denotes signed stress times volume in bar·Å³, with components xx, yy, zz, xy, xz, yz; kinetic and virial terms are included. Divide by an explicitly chosen atomic volume before interpreting local stress (and divide by 10000 to convert bar to GPa). Atomic volume is not uniquely defined. Global stress is normalized by the entire simulation box volume, which may include empty space for nonperiodic boundaries. Thermodynamic outputs are instantaneous, not time averages. To map atom types to elements, use configuration/metadata.json and config.json.

Final outputs are generated only if all stages complete successfully. Use a fresh directory or archive the existing results before rerunning; result files with the same names will be overwritten.\n`);return zip(entries);}
root.DLPackage={zip,build,newExportId,replicaEligible,studyError};if(typeof module!=='undefined')module.exports=root.DLPackage;
})(globalThis);
