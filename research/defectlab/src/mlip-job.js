/* Shared Simulation Designer/Job Builder path for validated CPU static MLIPs.
 * Existing native workflows retain their exact compiler/output contract.
 */
(function(root){
'use strict';
const get=(name,file)=>root[name]??(typeof module!=='undefined'?require(file):null);
const requireThat=(ok,message)=>{if(!ok)throw Error(message)};
const safe=s=>typeof s==='string'&&/^[A-Za-z0-9][A-Za-z0-9_.+-]{0,159}$/.test(s);
const digests=new WeakMap();
const mlip=s=>['emt','mace','chgnet'].includes(s);
const active=d=>mlip(d?.potential?.manual?.pair_style);
const mcKinds=['canonical_swap','sgc_transmute','fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc'];
async function compile(p){
 if(p.energyComparison){
  const manifest=p.energyComparison.manifest, cases=p.energyComparison.cases;
  requireThat(manifest?.schema==='simsforge.energy-comparison.v1'&&cases?.length>=2&&cases.length<=80&&manifest.cases.length===cases.length,'Invalid comparison manifest.');
  const specs=[];
  for(const [i,c] of cases.entries()){
   requireThat(c.id==='C'+String(i+1).padStart(3,'0')&&c.id===manifest.cases[i].id&&c.relax==='fixed','MLIP comparisons require fixed-cell cases.');
   const stage={kind:'minimization',ftol:manifest.settings.ftol,iterations:manifest.settings.maxiter};
   const d={...p.design,structure:{...p.design.structure,boundary:c.boundary,atom_count:c.atom_count},protocol:[stage]};
   const spec=JSON.parse((await compile({...p,design:d,data:c.data,metadata:{frozen_atom_ids:c.frozen_atom_ids||[]},energyComparison:null}))['ase-job.json']);
   specs.push({id:c.id,spec});
  }
  return {'mlip-comparison.json':JSON.stringify({schema:'simsforge.mlip-comparison.v1',manifest,cases:specs},null,2)+'\n'};
 }
 const d=p.design, style=d.potential.manual.pair_style, backend=d.backend, mapping=d.potential.manual.atom_type_mapping, files=p.potentialFiles||[];
 const ace=get('SFACE','./ace.js');
 requireThat(active(d)&&backend?.schema==='simsforge.backend.v1'&&backend.potential===style&&['ase','lammps'].includes(backend.engine)&&(style==='mace'||backend.engine==='ase'),'Invalid calculator/backend selection.');
 const registry=get('SFBackend','./backend-registry.js');const decision=registry.resolveBackend({engine:backend.engine,potential:style,requestedMethods:registry.protocolMethods(d.protocol),mpiRanks:1});requireThat(decision.ok,decision.errors.join(' '));
 requireThat(backend.device==='cpu','Only CPU execution is validated.');
 requireThat((!p.studySettings||p.studySettings.replicas===1&&p.studySettings.intent==='diagnostics')&&!p.energyComparison&&!p.nebPaths&&!p.quickStart&&!p.metadata?.mechanical?.enabled,'Comparison, calibration, NEB, guided workflows and automatic mechanical grips are not yet validated for these calculators.');
 requireThat(d.protocol?.length===1&&['energy','minimization',...mcKinds].includes(d.protocol[0].kind),'This CPU preview supports one energy evaluation, fixed-cell minimization, or static MC stage. Other protocols are not yet validated.');
 const stage=d.protocol[0], boundary=d.structure.boundary;
 requireThat(d.structure.atom_style==='atomic'&&boundary?.length===3&&boundary.every(x=>['p','f'].includes(x)),'Use an orthogonal atomic configuration with fixed or periodic boundaries.');
 requireThat(style!=='chgnet'||boundary.every(x=>x==='p'),'CHGNet currently requires a fully periodic cell.');
 const text=await p.data.text();
 requireThat(!/^\s*[^#\n]+\s+xy\s+xz\s+yz\s*(?:#.*)?$/m.test(text),'Triclinic cells are not yet supported.');
 ace.validateMapping(ace.dataLabels(text,p.metadata,d.structure.atom_types),mapping);
 const frozen=p.metadata?.frozen_atom_ids??[];
 requireThat(Array.isArray(frozen)&&frozen.every(Number.isSafeInteger)&&new Set(frozen).size===frozen.length&&frozen.every(x=>x>0),'Invalid fixed atom IDs.');
 const spec={schema:'simsforge.ase-job.v1',backend:{schema:backend.schema,engine:backend.engine,potential:style,device:'cpu'},type_mapping:mapping,boundary,frozen_atom_ids:frozen,threads:1};
 if(style==='mace'){
  requireThat(backend.trustedCheckpoint===true&&files.length===1&&files[0].size>0&&safe(files[0].name)&&/\.(model|pt)$/i.test(files[0].name),'Select one trusted native MACE checkpoint (.model or .pt).');
  requireThat(typeof backend.head==='string'&&backend.head.length<=100,'Invalid model head.');
  const crypto=root.crypto??(typeof module!=='undefined'?require('node:crypto').webcrypto:null);
  let digest=digests.get(files[0]);if(!digest){digest=crypto.subtle.digest('SHA-256',await files[0].arrayBuffer());digests.set(files[0],digest);}digest=await digest;
  Object.assign(spec.backend,{model_file:'potentials/mace.model',model_sha256:Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,'0')).join(''),original_model_name:files[0].name,...(backend.head?{head:backend.head}:{})});
 }else{
  requireThat(!files.length,'Remove unused potential files for the built-in calculator.');
  if(style==='chgnet'){requireThat(['0.3.0','0.2.0','r2scan'].includes(backend.modelName),'Choose a CHGNet model.');spec.backend.model_name=backend.modelName;}
 }
 let catalog=null;
 if(stage.kind==='energy')spec.method={kind:'energy'};
 else if(mcKinds.includes(stage.kind)){
  requireThat(boundary.every(x=>x==='p')&&!frozen.length,'Static MC preview requires full periodicity and no fixed groups.');
  requireThat(!stage.site_permissions&&!stage.pairRole&&!stage.composition_initialization&&!stage.checkpoint_end&&!p.metadata?.interstitials&&(!stage.gc_sampling||stage.gc_sampling==='static')&&(!stage.gc_reservoir||stage.gc_reservoir.mode==='manual'),'This MC preview supports simple static stages with manual chemical potentials; no restart, decorated site exchange, or calibration.');
  const comp=get('DLCompiler','./compiler.js');
  requireThat(comp?.buildMC,'Missing common Monte Carlo compiler; reload the page.');
  const plan=await comp.buildMC(p,d,boundary,text);
  const mc=plan.specs.get(0);catalog=plan.catalog;
  requireThat(!mc.bulk_reference&&!mc.gc_minimization&&!mc.site_canonical,'Only direct static MC is supported.');
  spec.method={kind:'mc',stage:mc};
 }else{
  requireThat(!stage.isotropicCellRelaxation,'Variable-cell optimization is not enabled in this static release.');
  requireThat(Number.isFinite(stage.ftol)&&stage.ftol>0&&Number.isSafeInteger(stage.iterations)&&stage.iterations>0&&stage.iterations<=100000,'Invalid force tolerance or iteration limit.');
  requireThat(['FIRE','CG','BFGS'].includes(backend.optimizer),'Choose an optimizer for this backend.');
  requireThat((backend.engine==='ase'?['FIRE','BFGS']:['FIRE','CG']).includes(backend.optimizer),'Optimizer does not match backend.');
  spec.method={kind:'minimize',algorithm:backend.optimizer,fmax_eV_A:stage.ftol,steps:stage.iterations};
 }
 return {'ase-job.json':JSON.stringify(spec,null,2)+'\n',...(catalog?{'mc_sites.json':JSON.stringify(catalog,null,2)+'\n'}:{})};
}
function resources(c,d){
 const errors=[];
 if(c.system_profile&&!/^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$/.test(c.system_profile))errors.push('Invalid system profile.');
 if(!safe(c.job_name))errors.push('Use a safe job name.');
 if(c.nodes!==1||c.mpi_processes_per_node!==1||c.gpus_per_node!==0)errors.push('CPU MLIP jobs require one node, one driver/rank, and zero GPUs.');
 if(!Number.isSafeInteger(c.threads_per_process)||c.threads_per_process<1||c.threads_per_process>1024)errors.push('Invalid CPU thread count.');
 if(c.replica_count!==1&&d.protocol?.[0]?.kind!=='energy_comparison')errors.push('Multiple MLIP tasks are not yet validated.');
 if(d.protocol?.[0]?.kind==='energy_comparison'&&c.replica_execution==='array'&&(c.scheduler!=='slurm'||c.environment!=='hpc'||!Number.isSafeInteger(c.energy_concurrency)||c.energy_concurrency<1||c.energy_concurrency>c.replica_count))errors.push('MLIP comparison arrays require SLURM and a valid concurrency limit.');
 if(c.environment==='local'&&c.os==='Windows')errors.push('Use Linux, macOS (ASE only), or a Linux HPC cluster.');
 if(d.backend.engine==='lammps'&&c.environment==='local'&&c.os!=='Linux')errors.push('Native ML-MACE currently requires Linux.');
 if(c.environment==='hpc'&&!['slurm','pbs'].includes(c.scheduler))errors.push('Unsupported scheduler.');
 if(c.environment==='hpc'&&(!/^\d{1,6}:[0-5]\d:[0-5]\d$/.test(c.walltime)||[c.account,c.queue].some(x=>x&&!safe(x))||(c.memory_gb_per_node!=null&&(!Number.isSafeInteger(c.memory_gb_per_node)||c.memory_gb_per_node<1))))errors.push('Invalid scheduler resource setting.');
 return errors;
}
function schedulerScript(c,d,role){
 const pack=get('DLPackage','./package.js');
 const array=d.protocol?.[0]?.kind==='energy_comparison'&&c.replica_execution==='array';
 const original=pack.schedulerScript(c,role,{energyArray:array});
 const prefix=original.split('\n').filter(x=>x.startsWith('#!')||x.startsWith('#SBATCH')||x.startsWith('#PBS')).join('\n');
 return prefix+'\nset -eo pipefail\ncd "'+(c.scheduler==='slurm'?'${SLURM_SUBMIT_DIR:?Submit from package root}':'${PBS_O_WORKDIR:?Submit from package root}')+'"\n'+'bash '+(role==='prepare'?'preflight.sh':role==='aggregate'?'run.sh --aggregate':array?'run.sh --case "${SLURM_ARRAY_TASK_ID:?Missing array index}"':'run.sh')+'\n';
}
function scripts(c,d){
 const native=d.backend.engine==='lammps',comparison=d.protocol?.[0]?.kind==='energy_comparison', cmd=comparison?'python3 mlip_comparison.py':(native?'"${MACE_MPI_LAUNCHER:?MPI launcher not configured}" -np 1 ':'')+'python3 execute.py';
 const pre='#!/bin/bash\nset -eo pipefail\ncd "$(dirname "$0")"\nsource ./mlip-environment.sh\nexport SF_THREADS='+c.threads_per_process+'\nsf_mlip_environment '+d.backend.engine+' '+d.backend.potential+' ';
 const probe=pre+'prepare\n'+(native&&!comparison?'python3 execute.py --convert\n':'')+cmd+' --check\n';
 const run=pre+'production\n'+cmd+(comparison?' "$@"':'')+'\n';
 return {probe,run};
}
async function build(p,c,load){
 const errors=resources(c,p.design);requireThat(!errors.length,errors.join(' '));
 const files=await compile(p);
 requireThat(JSON.stringify(files)===JSON.stringify(p.compiled?.files),'Design changed. Recompile before packaging.');
 const comparison=files['mlip-comparison.json']?JSON.parse(files['mlip-comparison.json']):null;
 const spec=comparison?comparison.cases[0].spec:JSON.parse(files['ase-job.json']);spec.threads=c.threads_per_process;
 const pack=get('DLPackage','./package.js'), entries=[],add=(k,v)=>entries.push([c.job_name+'/'+k,v]);
 add('configuration/structure.data',p.data);
 if(p.metadata)add('configuration/metadata.json',JSON.stringify(p.metadata,null,2)+'\n');
 add('config.json',JSON.stringify({design:p.design,job:c},null,2)+'\n');
 if(comparison){for(const item of comparison.cases)item.spec.threads=c.threads_per_process;add('mlip-comparison.json',JSON.stringify(comparison,null,2)+'\n');for(const item of p.energyComparison.cases)add('configuration/comparison/'+item.id+'.data',item.data);add('mlip_comparison.py',await load('mlip_comparison.py'));}else add('ase-job.json',JSON.stringify(spec,null,2)+'\n');
 if(spec.method.kind==='mc'){
  const pure=get('SimsForgeMCPython','./mc-python-assets.js');
  requireThat(pure?.['ase_state.py']&&pure?.['engine.py'],'Missing common MC runtime.');
  for(const [n,v] of Object.entries(pure))if(/^(?:__init__|engine|ase_state|retention|site_canonical|gc_reference|csro|csro_pairs)\.py$/.test(n))add('mc/'+n,v);
  if(files['mc_sites.json'])add('sims_file/mc_sites.json',files['mc_sites.json']);
 }
 add('execute.py',await load('ase_runtime.py'));add('mlip_workflow.py',await load('mlip_workflow.py'));add('mlip-environment.sh',await load('mlip-environment.sh'));add('mlip-python-setup.sh',await load('mlip-python-setup.sh'));
 if(spec.backend.engine==='lammps'){add('native_mace.py',await load('native_mace.py'));add('native-mpi-runtime.sh',await load('native-mpi-runtime.sh'));add('build-mace.sh',await load('build-mace.sh'));}
 if(spec.backend.potential==='mace')add('potentials/mace.model',p.potentialFiles[0]);
 const shell=scripts(c,p.design);
 add('site-setup.sh',c.system_profile?'source "$HOME/.simsforge/profiles/'+c.system_profile+'/environment.sh"\n':(c.environment_setup||'')+'\n');
 add('preflight.sh',shell.probe);add('run.sh',shell.run);
 if(c.environment==='hpc'){
  add('logging/','');add('prepare.sh',schedulerScript(c,p.design,'prepare'));add('production.sh',schedulerScript(c,p.design,'production'));
  const array=!!comparison&&c.replica_execution==='array';
  if(array){requireThat(c.replica_count===comparison.cases.length,'Comparison array count does not match cases.');add('aggregate.sh',schedulerScript(c,p.design,'aggregate'));}
  add('submit.sh',pack.schedulerSubmit(c,array,false));
 }
 add('README.txt','CPU '+spec.backend.engine+' / '+spec.backend.potential+' static job.\nLocal: bash preflight.sh && bash run.sh. HPC: bash submit.sh (or bash submit.sh --dry-run).\nA successful exact-geometry calculation is required in preflight. Checkpoint files must be trusted. CPU static preview; no GPU, MD, NEB, calibration or coupled protocols.\nResults: summary.json, final.extxyz, forces.csv; MC uses standard history and stage summary plus final.data.\n');
 return pack.zip(entries);
}
const api={active,compile,build,resources,schedulerScript,scripts};
root.SFMLIPJob=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
