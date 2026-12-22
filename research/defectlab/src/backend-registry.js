// v0.16.0 experimental registry foundation. Not wired into production compiler.
const legacyStyles = ['eam','eam/alloy','eam/fs','adp','meam','pace'];
export const engines = Object.freeze({
  lammps: {status:'legacy', adapter:'lammps'},
  ase: {status:'planned', adapter:'ase'}
});
export const potentials = Object.freeze(Object.fromEntries([
  ...legacyStyles.map(id=>[id,{engines:['lammps'],status:'legacy'}]),
  ['mace',{engines:['lammps','ase'],status:'planned'}],
  ['chgnet',{engines:['ase'],status:'planned'}],
  ['pfp',{engines:['ase','lammps'],status:'deferred'}]
]));
export const methods = Object.freeze({
  minimize:{requires:['energy','forces']},
  md:{requires:['energy','forces']},
  npt:{requires:['energy','forces','stress']},
  mc:{requires:['energy','mutation','rollback']},
  neb:{requires:['energy','forces']}
});
export const runtimes = Object.freeze({
  local:{scheduler:null}, slurm:{scheduler:'slurm'}, pbs:{scheduler:'pbs'}
});
// Fail closed: planned combinations must not be exported as executable jobs.
export function resolveBackend({engine='lammps',potential,runtime='local'}={}) {
  const errors=[];
  if(!Object.hasOwn(engines,engine)) errors.push('Unknown engine');
  if(!Object.hasOwn(potentials,potential)) errors.push('Unknown potential');
  if(!Object.hasOwn(runtimes,runtime)) errors.push('Unknown runtime');
  if(!errors.length){
    if(!potentials[potential].engines.includes(engine)) errors.push('Incompatible engine and potential');
    if(engines[engine].status!=='legacy'||potentials[potential].status!=='legacy') errors.push('Backend not yet enabled');
  }
  return {ok:errors.length===0,errors,engine,potential,runtime};
}
