/* Experimental backend contract, milestone v0.16.0.
 * Keep this script usable by both static HTML and Node regression tests.
 */
(function(root){
'use strict';
const schema='simsforge.backend.v1';
const legacyStyles=['eam','eam/alloy','eam/fs','adp','meam','pace'];
const engines=Object.freeze({
 lammps:Object.freeze({status:'legacy',adapter:'lammps',parallelism:'native MPI',capabilities:['energy','forces','stress','mutation','rollback','md','neb']}),
 ase:Object.freeze({status:'experimental',adapter:'ase',parallelism:'calculator-specific; one driver per job',capabilities:['energy','forces','stress','mutation','rollback']})
});
const potentials=Object.freeze(Object.fromEntries([
 ...legacyStyles.map(id=>[id,{engines:['lammps'],status:'legacy'}]),
 ['emt',{engines:['ase'],status:'experimental'}],
 ['mace',{engines:['lammps','ase'],status:'preview',interfaces:{ase:'native model',lammps:'converted native model; CPU static only'}}],
 ['chgnet',{engines:['ase'],status:'experimental'}],
 ['pfp',{engines:['ase','lammps'],status:'deferred'}]
]));
const methods=Object.freeze({
 energy:{requires:['energy']},
 minimize:{requires:['energy','forces']},
 md:{requires:['energy','forces','md']},
 npt:{requires:['energy','forces','stress','md']},
 mc:{requires:['energy','mutation','rollback']},
 neb:{requires:['energy','forces','neb']}
});
const runtimes=Object.freeze({local:{scheduler:null},slurm:{scheduler:'slurm'},pbs:{scheduler:'pbs'}});
function resolveBackend({engine='lammps',potential,runtime='local',requestedMethods=[],mpiRanks=1}={}){
 const errors=[];
 if(!Object.hasOwn(engines,engine))errors.push('Unknown engine: '+engine);
 if(!Object.hasOwn(potentials,potential))errors.push('Unknown potential: '+potential);
 if(!Object.hasOwn(runtimes,runtime))errors.push('Unknown runtime: '+runtime);
 if(!Number.isSafeInteger(mpiRanks)||mpiRanks<1)errors.push('Invalid MPI rank count.');
 if(!Array.isArray(requestedMethods)||requestedMethods.some(x=>!Object.hasOwn(methods,x)))errors.push('Unknown simulation method.');
 if(!errors.length){
  if(!potentials[potential].engines.includes(engine))errors.push('Incompatible engine and potential.');
  const enabled=engine==='lammps'?['legacy','preview'].includes(potentials[potential].status):['experimental','preview'].includes(potentials[potential].status);
  if(!enabled)errors.push('Backend not yet enabled.');
  for(const method of requestedMethods)for(const capability of methods[method].requires)
   if(!engines[engine].capabilities.includes(capability))errors.push(method+' requires '+capability+'.');
  if((engine==='ase'||potential==='mace')&&mpiRanks!==1)errors.push('This MLIP requires one driver process.');
  if((engine==='ase'||potential==='mace')&&requestedMethods.some(x=>!['energy','minimize','mc'].includes(x)))errors.push('CPU preview: requested method is not yet validated.');
 }
 return {ok:!errors.length,errors,schema,engine,potential,runtime,requestedMethods,mpiRanks};
}
function protocolMethods(protocol){
 if(!Array.isArray(protocol))throw Error('No protocol.');
 return [...new Set(protocol.map(s=>{
  if(s.kind==='minimization'||s.kind==='energy_comparison')return 'minimize';
  if(s.kind==='energy')return 'energy';
  if(s.kind==='neb')return 'neb';
  if(/canonical|sgc|gcmc/.test(s.kind))return 'mc';
  if(['equilibration','annealing','relaxation','dynamics','loading'].includes(s.kind))return s.ensemble==='NPT'?'npt':'md';
  throw Error('Unknown simulation method: '+s.kind);
 }))];
}
// Compatibility: old designs have no backend descriptor. Do not mutate them.
function legacySpec(design,job){
 const manual=design?.potential?.manual;
 if(manual?.pair_style==='mace')throw Error('Native MACE must use the CPU MLIP exporter.');
 const explicit=design?.backend;
 if(explicit!=null&&(explicit.schema!==schema||explicit.engine!=='lammps'||explicit.potential!==manual?.pair_style))
  throw Error('The native compiler only accepts matching LAMMPS backend descriptors.');
 const runtime=job?.environment==='hpc'?job.scheduler:'local';
 const mpiRanks=job?job.nodes*job.mpi_processes_per_node:1;
 const result=resolveBackend({engine:'lammps',potential:manual?.pair_style,runtime,mpiRanks,requestedMethods:protocolMethods(design?.protocol)});
 if(!result.ok)throw Error(result.errors.join(' '));
 return result;
}
const api=Object.freeze({schema,engines,potentials,methods,runtimes,resolveBackend,protocolMethods,legacySpec});
root.SFBackend=api;
if(typeof module!=='undefined')module.exports=api;
})(globalThis);
