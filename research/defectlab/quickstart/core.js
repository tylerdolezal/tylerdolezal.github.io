/* Pure workflow resolution and manifest contract for simsForge Quick Start. */
(function(root){
'use strict';

const SCHEMA_VERSION=1;
const MANIFEST_NAME='simsforge-project.json';
const DEFAULT_CONDITIONS=Object.freeze({
  temperatureK:900, timestepFs:1, steps:10000, dampingPs:0.1, logEvery:100,
});
const freeze=value=>{
  if(value && typeof value==='object' && !Object.isFrozen(value)){
    Object.values(value).forEach(freeze);
    Object.freeze(value);
  }
  return value;
};
const index=entries=>Object.fromEntries(entries.map(e=>[e.id,e]));
const registries=freeze({
  objectives:index([
    {id:'thermal-equilibration',title:'Equilibrate a bulk crystal',description:'Inspect whether temperature and energies settle at a fixed volume.'},
    {id:'csro-grain-boundary',title:'Compare chemical short-range order near a grain boundary and in bulk',description:'Compare shell-resolved chemical ordering with a matched periodic bulk reference.'},
  ]),
  systems:index([
    {id:'periodic-bulk',title:'Periodic bulk crystal',description:'Build a bulk crystal or alloy in CrystalLab.',supported:true,boundary:['p','p','p']},
    {id:'bulk-and-bicrystal',title:'Matched bulk and bicrystal',description:'Two configurations with the same potential, target temperature and overall composition.',supported:false,blocker:'Building and registering a grain boundary bicrystal against a matched bulk reference is not supported yet.'},
  ]),
  methods:index([
    {id:'md-nvt',title:'NVT molecular dynamics',description:'Fixed particle number, volume and target temperature.',supported:true},
    {id:'canonical-mc-md',title:'Canonical MC/MD',description:'Swap atom identities at fixed composition and relax atomic coordinates.',supported:false,blocker:'The current LAMMPS compiler cannot generate composition-conserving MC/MD sampling.'},
  ]),
  observables:index([
    {id:'thermo-history',title:'Thermodynamic history',description:'Temperature and energy versus MD step; inspect traces for drift, not proof of equilibrium.',supported:true,requiredColumns:['Step','Temp'],optionalColumns:['v_dl_pepa']},
    {id:'spatial-csro',title:'Position-resolved Warren–Cowley parameters',description:'Shell-resolved pair ordering by distance from the grain boundary, with composition profiles to help distinguish segregation from ordering.',supported:false,blocker:'Position-resolved CSRO and composition analysis are not implemented yet.'},
  ]),
});
const template=freeze([
  {id:'bulk-equilibration',title:'Bulk thermal equilibration',objectiveId:'thermal-equilibration',systemId:'periodic-bulk',methodId:'md-nvt',observableIds:['thermo-history'],requiredFiles:['equilibrate_001.log'],tasks:[
    {id:'structure',title:'Build a periodic bulk crystal',description:'Use CrystalLab in Bulk mode; keep all three directions periodic.',dependsOn:[]},
    {id:'potential',title:'Select a compatible potential',description:'Use the shared Simulation Designer to choose the potential files and verify their atom-type mapping.',dependsOn:['structure']},
    {id:'conditions',title:'Set temperature and duration',description:'Use one NVT equilibration stage and retain its thermodynamic log.',dependsOn:['structure']},
    {id:'export',title:'Compile and export the job',description:'Use the native LAMMPS compiler and Job Builder.',dependsOn:['potential','conditions']},
    {id:'run',title:'Run LAMMPS on your machine or cluster',description:'Use the supplied execution script and keep the results folder.',dependsOn:['export']},
    {id:'analyze',title:'Inspect temperature and energy histories',description:'Import the results folder into Analyze Results.',dependsOn:['run']},
  ]},
  {id:'bulk-gb-csro',title:'Bulk versus grain boundary CSRO',objectiveId:'csro-grain-boundary',systemId:'bulk-and-bicrystal',methodId:'canonical-mc-md',observableIds:['spatial-csro'],requiredFiles:[],tasks:[
    {id:'structure',title:'Prepare matched bulk and bicrystal cells',description:'Use the same global composition and potential; document boundary character and orientation.',dependsOn:[]},
    {id:'sampling',title:'Equilibrate and sample both cells',description:'Use composition-conserving swaps, matched temperature, and replicate sampling.',dependsOn:['structure']},
    {id:'analyze',title:'Compare shell order and composition near the boundary',description:'Retain species-resolved snapshots and report the neighbor rule, composition reference and sampling uncertainty.',dependsOn:['sampling']},
  ]},
]);
const workflows=freeze(template.map(workflow=>{
  const entries=[registries.systems[workflow.systemId],registries.methods[workflow.methodId],
    ...workflow.observableIds.map(id=>registries.observables[id])];
  const blockers=entries.filter(e=>!e.supported).map(e=>e.blocker);
  return {...workflow,available:blockers.length===0,blockers};
}));
function resolve({objectiveId,methodId,systemId,observableId}={}){
  return workflows.filter(w=>
    (objectiveId==null||w.objectiveId===objectiveId) && (methodId==null||w.methodId===methodId) &&
    (systemId==null||w.systemId===systemId) && (observableId==null||w.observableIds.includes(observableId)));
}
function getWorkflow(id){return workflows.find(w=>w.id===id);}
function makeID(){
  if(root.crypto?.randomUUID) return root.crypto.randomUUID();
  if(root.crypto?.getRandomValues){
    return Array.from(root.crypto.getRandomValues(new Uint8Array(16)),v=>v.toString(16).padStart(2,'0')).join('');
  }
  if(typeof module==='object' && module.exports) return require('node:crypto').randomUUID();
  throw Error('A browser with secure random ID generation is required.');
}
const record=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const positive=x=>typeof x==='number'&&Number.isFinite(x)&&x>0;
const positiveInteger=x=>Number.isSafeInteger(x)&&x>0;
const sameList=(a,b)=>Array.isArray(a)&&a.length===b.length&&a.every((v,i)=>v===b[i]);
function conditionErrors(c){
  if(!record(c)) return ['Project conditions are missing.'];
  const problems=[];
  if(!positive(c.temperatureK)) problems.push('Temperature must be positive (K).');
  if(!positive(c.timestepFs)) problems.push('Timestep must be positive (fs).');
  if(!positiveInteger(c.steps)) problems.push('Step count must be a positive integer.');
  if(!positive(c.dampingPs)) problems.push('Thermostat damping must be positive (ps).');
  if(!positiveInteger(c.logEvery)||c.logEvery>c.steps) problems.push('Log interval must be a positive integer no larger than the step count.');
  const dt=c.timestepFs/1000, duration=c.steps*dt;
  if(positive(c.timestepFs)&&positiveInteger(c.steps)&&(!positive(dt)||!positive(duration)||Math.round(duration/dt)!==c.steps)){
    problems.push('Timestep and step count cannot be represented by the simulation compiler.');
  }
  return problems;
}
function createProject(workflowId, overrides={}){
  const w=getWorkflow(workflowId);
  if(!w) throw Error('Unknown Quick Start workflow.');
  if(!w.available) throw Error(w.blockers.join(' '));
  if(!record(overrides)) throw Error('Invalid Quick Start conditions.');
  const conditions=Object.fromEntries(Object.entries(DEFAULT_CONDITIONS).map(([k,v])=>[k,Object.hasOwn(overrides,k)?overrides[k]:v]));
  const problems=conditionErrors(conditions);
  if(problems.length) throw Error(problems.join(' '));
  return {
    schemaVersion:SCHEMA_VERSION,projectId:makeID(),
    workflowId:w.id,objectiveId:w.objectiveId,systemId:w.systemId,methodId:w.methodId,
    observableIds:[...w.observableIds],conditions,
    analysis:{observableIds:[...w.observableIds],requiredFiles:[...w.requiredFiles]},
  };
}
function validateProject(project){
  if(!record(project)) return ['Project manifest must be a JSON object.'];
  if(project.schemaVersion!==SCHEMA_VERSION) return ['Unsupported Quick Start manifest schema version.'];
  const w=getWorkflow(project.workflowId);
  if(!w?.available) return ['Unsupported Quick Start workflow.'];
  const problems=[];
  if(typeof project.projectId!=='string'||!/^[a-zA-Z0-9_-]{1,120}$/.test(project.projectId)) problems.push('Invalid or missing project ID.');
  for(const k of ['objectiveId','systemId','methodId']){
    if(project[k]!==w[k]) problems.push('Manifest '+k+' does not match the workflow.');
  }
  if(!sameList(project.observableIds,w.observableIds)||!sameList(project.analysis?.observableIds,w.observableIds)){
    problems.push('Manifest observables do not match the workflow.');
  }
  if(!sameList(project.analysis?.requiredFiles,w.requiredFiles)){
    problems.push('Manifest required result files do not match the workflow.');
  }
  return problems.concat(conditionErrors(project.conditions));
}
function projectProtocol(project){
  const failures=validateProject(project);
  if(failures.length) throw Error(failures.join(' '));
  const c=project.conditions;
  return [{
    id:1,kind:'equilibration',ensemble:'NVT',temp:c.temperatureK,dt:c.timestepFs,
    duration:c.steps*(c.timestepFs/1000),damping:c.dampingPs,
    tokens:[{kind:'log',frequency:c.logEvery}],
  }];
}
function validateDesign(project,design,metadata){
  const errors=validateProject(project);
  if(errors.length) return errors;
  if(design?.structure?.atom_style!=='atomic'||!sameList(design?.structure?.boundary,['p','p','p'])){
    errors.push('Quick Start requires an atomic style bulk structure with all directions periodic.');
  }
  if(metadata && (metadata.geometry!=='bulk'||metadata.defect||metadata.defect_inserted||metadata.frozen_atom_ids?.length)){
    errors.push('Quick Start requires an unmodified bulk configuration from CrystalLab.');
  }
  const [expected]=projectProtocol(project);
  const actual=design?.protocol?.[0];
  if(design?.protocol?.length!==1||actual?.kind!==expected.kind||actual?.ensemble!==expected.ensemble){
    errors.push('Quick Start requires exactly one NVT equilibration stage.');
  }else{
    const log=Array.isArray(actual.tokens)?actual.tokens.find(t=>t?.kind==='log'):undefined;
    const close=(a,b)=>positive(a)&&Math.abs(a-b)<=1e-9*Math.max(Math.abs(a),Math.abs(b));
    if(!close(actual.temp,expected.temp)||!close(actual.dt,expected.dt)||
       !close(actual.damping,expected.damping)||!close(actual.duration,expected.duration)||
       Math.round(actual.duration/(actual.dt/1000))!==project.conditions.steps||log?.frequency!==expected.tokens[0].frequency){
      errors.push('The compiled NVT conditions or log interval do not match the Quick Start project.');
    }
  }
  return errors;
}
// Only declared dependencies determine readiness. Completion is supplied by
// actual handoffs/results, never inferred from viewing a page.
function taskStatus(workflowId, completeIds=[]){
  const w=getWorkflow(workflowId);
  if(!w) throw Error('Unknown Quick Start workflow.');
  const completed=new Set(completeIds), accepted=new Set();
  return w.tasks.map(t=>{
    const ready=w.available&&t.dependsOn.every(id=>accepted.has(id));
    if(ready&&completed.has(t.id)) accepted.add(t.id);
    return {...t,status:!w.available?'unavailable':accepted.has(t.id)?'complete':ready?'ready':'blocked'};
  });
}
const api=Object.freeze({SCHEMA_VERSION,MANIFEST_NAME,DEFAULT_CONDITIONS,registries,workflows,
  resolve,getWorkflow,createProject,validateProject,projectProtocol,validateDesign,taskStatus});
root.QuickStart=api;
if(typeof module==='object'&&module.exports) module.exports=api;
})(globalThis);
