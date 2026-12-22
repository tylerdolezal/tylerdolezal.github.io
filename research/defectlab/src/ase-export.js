/* Separate experimental ASE package path: no LAMMPS input compiler or launcher. */
(function(root){
'use strict';
const requireThat=(condition,message)=>{if(!condition)throw Error(message)};
const safeName=s=>typeof s==='string'&&/^[A-Za-z0-9][A-Za-z0-9_.-]{0,79}$/.test(s);
function createSpec(options){
 const registry=root.SFBackend??(typeof module!=='undefined'?require('./backend-registry.js'):null);
 const {potential,method,mapping,boundary,frozenIds=[],threads,runtime='local',device='cpu'}=options;
 requireThat(registry,'Backend registry missing. Reload.');
 requireThat(['emt','mace','chgnet'].includes(potential)&&['cpu','cuda'].includes(device)&&(potential!=='emt'||device==='cpu'),'Invalid calculator/device selection.');
 if(potential==='mace')requireThat(typeof options.modelSha256==='string'&&/^[0-9a-f]{64}$/.test(options.modelSha256)&&safeName(options.modelName),'Upload a trusted MACE checkpoint.');
 if(potential==='chgnet')requireThat(['0.3.0','0.2.0','r2scan'].includes(options.chgnetModel),'Choose a CHGNet pretrained model.');
 if(potential==='chgnet')requireThat(Array.isArray(boundary)&&boundary.join(' ')==='p p p','CHGNet requires fully periodic cells in this milestone.');
 if(options.head)requireThat(typeof options.head==='string'&&options.head.length<=100,'Invalid MACE model head.');
 requireThat(method&&['energy','minimize'].includes(method.kind),'Choose energy or fixed-cell minimization.');
 const decision=registry.resolveBackend({engine:'ase',potential,runtime,requestedMethods:[method.kind],mpiRanks:1});
 requireThat(decision.ok,decision.errors.join(' '));
 requireThat(Array.isArray(mapping)&&mapping.length&&mapping.every(x=>/^[A-Z][a-z]?$/.test(x)),'Map every atom type to an element.');
 requireThat(Array.isArray(boundary)&&boundary.length===3&&boundary.every(x=>x==='p'||x==='f'),'ASE requires fixed or periodic boundary conditions; shrink-wrap is unsupported.');
 requireThat(Array.isArray(frozenIds)&&new Set(frozenIds).size===frozenIds.length&&frozenIds.every(x=>Number.isSafeInteger(x)&&x>0),'Invalid frozen atom IDs.');
 requireThat(Number.isSafeInteger(threads)&&threads>=1&&threads<=1024,'Set a positive integer CPU thread count.');
 if(method.kind==='minimize')requireThat(['BFGS','FIRE'].includes(method.algorithm)&&Number.isFinite(method.fmax_eV_A)&&method.fmax_eV_A>0&&Number.isSafeInteger(method.steps)&&method.steps>=1&&method.steps<=100000,'Invalid ASE minimization settings.');
 const backend={schema:registry.schema,engine:'ase',potential,device};
 if(potential==='mace')Object.assign(backend,{model_file:'potentials/mace.model',model_sha256:options.modelSha256,original_model_name:options.modelName,...(options.head?{head:options.head}:{})});
 if(potential==='chgnet')backend.model_name=options.chgnetModel;
 return {schema:'simsforge.ase-job.v1',backend,type_mapping:[...mapping],boundary:[...boundary],frozen_atom_ids:[...frozenIds],threads,method:{...method}};
}
function schedulerScript(name,spec,runtime,wall,memory){
 requireThat(['slurm','pbs'].includes(runtime),'Unknown scheduler.');
 requireThat(/^\d{1,3}:[0-5]\d:[0-5]\d$/.test(wall)&&wall.split(':').some(Number),'Enter HH:MM:SS walltime.');
 requireThat(Number.isSafeInteger(memory)&&memory>0,'Set positive integer memory (GB).');
 const gpu=spec.backend.device==='cuda';
 const lines=runtime==='slurm'?['#!/bin/bash','#SBATCH --job-name='+name,'#SBATCH --nodes=1','#SBATCH --ntasks=1','#SBATCH --cpus-per-task='+spec.threads,'#SBATCH --mem='+memory+'G','#SBATCH --time='+wall,...(gpu?['#SBATCH --gpus-per-node=1']:[]),'cd "${SLURM_SUBMIT_DIR:?Submit from package root}"']:
 ['#!/bin/bash','#PBS -N '+name,'#PBS -l select=1:ncpus='+spec.threads+':mpiprocs=1:mem='+memory+'gb'+(gpu?':ngpus=1':''),'#PBS -l walltime='+wall,'cd "${PBS_O_WORKDIR:?Submit from package root}"'];
 return [...lines,'set -eu','export OMP_NUM_THREADS='+spec.threads,'# Activate the prepared ASE calculator environment before submitting.','python3 execute.py'].join('\n')+'\n';
}
async function build(options,source,runner){
 const pack=root.DLPackage??(typeof module!=='undefined'?require('./package.js'):null);
 let model=options.model;
 if(options.potential==='mace'){
  requireThat(model?.size>0&&typeof model.arrayBuffer==='function'&&safeName(model.name)&&/\.(model|pt)$/i.test(model.name),'Upload a trusted native MACE .model or .pt checkpoint, not a converted LAMMPS model.');
  const crypto=root.crypto??(typeof module!=='undefined'?require('node:crypto').webcrypto:null);
  requireThat(crypto?.subtle,'Secure fingerprint computation unavailable.');
  const digest=new Uint8Array(await crypto.subtle.digest('SHA-256',await model.arrayBuffer()));
  options={...options,modelName:model.name,modelSha256:Array.from(digest,b=>b.toString(16).padStart(2,'0')).join('')};
 }
 const spec=createSpec(options);
 requireThat(safeName(options.name),'Choose a safe job name (letters, digits, dots, underscores, hyphens).');
 requireThat(source?.size>0&&typeof source.text==='function','Import an atomic LAMMPS data file.');
 requireThat(typeof runner==='string'&&runner.includes('simsforge.ase-job.v1'),'ASE runtime missing. Reload.');
 const data=await source.text(), declared=Number(data.match(/^\s*(\d+)\s+atom types\s*(?:#.*)?$/m)?.[1]);
 requireThat(declared===spec.type_mapping.length,'Map every declared atom type, including empty types.');
 requireThat(!/^\s*[^#\n]+\s+xy\s+xz\s+yz\s*(?:#.*)?$/m.test(data),'Triclinic cells are not supported in this milestone.');
 requireThat(pack?.zip,'ZIP exporter missing. Reload.');
 const entries=[], add=(p,v)=>entries.push([options.name+'/'+p,v]);
 add('configuration/structure.data',source);
 add('ase-job.json',JSON.stringify(spec,null,2)+'\n');
 add('execute.py',runner);
 if(spec.backend.potential==='mace')add('potentials/mace.model',model);
 if(options.runtime&&options.runtime!=='local')add('submit.sh',schedulerScript(options.name,spec,options.runtime,options.walltime,options.memory));
 return pack.zip(entries);
}
const api={createSpec,build,schedulerScript};
root.SFASEExport=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
