/* Scientific workflow definitions. A preset configures an ordinary editable
 * simulation protocol; this release exports one phase at a time. */
(function(root){
'use strict';
const SCHEMA='simsforge.workflow.v1';
const definitions=Object.freeze({
 chemical_potential_mapping:Object.freeze({
  label:'Chemical potential mapping',
  nodes:Object.freeze([
   {id:'relax_bulk',kind:'bulk_relaxation',label:'Relax the bulk structure',depends_on:[]},
   {id:'energy_probe',kind:'dilute_transmutation_probe',label:'Estimate the signed Δμ range',depends_on:['relax_bulk']},
   {id:'coarse_sweep',kind:'sgc_condition_matrix',label:'Measure composition response',depends_on:['energy_probe']},
   {id:'targeted_sweep',kind:'sgc_condition_matrix',label:'Explore the target composition range',depends_on:['coarse_sweep']}
  ]),
  phases:Object.freeze({
   discovery:{label:'Map chemical potential',description:'Estimate the signed Δμ range and measure the composition response.',mode:'probe',nodes:['relax_bulk','energy_probe','coarse_sweep']},
   targeted:{label:'Explore a composition window',description:'Use compatible observations from your Knowledge Library to target an at.% range.',mode:'guided',nodes:['relax_bulk','targeted_sweep']}
  })
 })
});
const definition=definitions.chemical_potential_mapping;
function order(nodes){
 if(!Array.isArray(nodes)||!nodes.length)throw Error('Workflow has no stages.');
 const byId=new Map();
 for(const n of nodes){
  if(!n||typeof n.id!=='string'||!n.id||byId.has(n.id)||!Array.isArray(n.depends_on)||new Set(n.depends_on).size!==n.depends_on.length)throw Error('Invalid workflow stage definition.');
  byId.set(n.id,n);
 }
 const result=[],visiting=new Set(),done=new Set();
 function visit(id){
  if(done.has(id))return;
  if(visiting.has(id))throw Error('Workflow contains a cyclic dependency.');
  const n=byId.get(id);if(!n)throw Error('Workflow has an unknown dependency: '+id);
  visiting.add(id);n.depends_on.forEach(visit);visiting.delete(id);done.add(id);result.push(n);
 }
 for(const id of byId.keys())visit(id);
 return result;
}
function eligible({structure,boundary,metadata,mapping,guided,neb}={}){
 if(guided||neb)return 'Presets are available in Custom Build.';
 if(!structure)return 'Transfer a binary bulk structure from crystalLab first.';
 if(metadata?.geometry!=='bulk'||metadata?.defect||metadata?.defect_inserted||metadata?.frozen_atom_ids?.length||metadata?.mechanical?.enabled||boundary?.join(' ')!=='p p p')return 'Chemical potential mapping requires defect-free, fully periodic bulk from crystalLab.';
 const ids=Array.from({length:structure.t},(_,i)=>i+1).filter(id=>structure.counts[id]>0);
 if(ids.length!==2||structure.t!==2)return 'Choose a bulk structure with two populated atom types.';
 if(!Array.isArray(mapping)||ids.some(id=>!/^[A-Z][a-z]?$/.test(mapping[id-1]??''))||new Set(mapping).size!==2)return 'Map both atom types to distinct elements.';
 return '';
}
function apply(stage,phase,context,previous){
 const error=eligible(context);if(error)throw Error(error);
 const option=definition.phases[phase];if(!option)throw Error('Unknown workflow phase.');
 const ids=[1,2],ref=ids.includes(previous?.reference_type)?previous.reference_type:ids.slice().sort((a,b)=>context.structure.counts[b]-context.structure.counts[a]||a-b)[0];
 const prior=previous?.sgcStudy??{};
 const base={
  active_types:ids,reference_type:ref,delta_mu_eV:{1:0,2:0},
  swap_types:[...(previous?.swap_types?.length===2?previous.swap_types:ids)],
  swap_move_fraction:['probe','guided'].includes(prior.mode)&&previous?.swap_move_fraction>0&&previous.swap_move_fraction<1?previous.swap_move_fraction:.2,
  attempts:Number.isSafeInteger(previous?.attempts)&&previous.attempts>0?previous.attempts:40000,
  temperature_K:previous?.temperature_K??600,
  seed:previous?.seed??stage.seed,snapshot_every:previous?.snapshot_every??stage.snapshot_every,
  sgcStudy:{...prior,mode:option.mode,temperatures:prior.temperatures??'',points:Number.isSafeInteger(prior.points)&&prior.points>=2&&prior.points<=100?prior.points:phase==='discovery'?9:6,guideLow:prior.guideLow??5,guideHigh:prior.guideHigh??30},
  workflow_preset:{id:'chemical_potential_mapping',phase}
 };
 return {...stage,...base};
}
function selected(design){
 const protocol=design?.protocol??[],stage=protocol.length===1?protocol[0]:null;
 const mark=stage?.workflow_preset,def=definitions[mark?.id],phase=def?.phases[mark?.phase];
 if(!phase||!['sgc_transmute','hybrid_c_sgc'].includes(stage.kind)||stage.sgcStudy?.mode!==phase.mode||stage.active_types?.length!==2)return null;
 return {mark,def,phase,stage};
}
function manifest(design,matrix,exportId){
 const current=selected(design);if(!current||!matrix||matrix.discovery_mode!==current.phase.mode)return null;
 const {mark,def,phase,stage}=current,nodes=order(def.nodes);
 // This is an export descriptor, not a completion report. A targeted export
 // uses the library; it need not originate from one particular discovery run.
 return {schema:SCHEMA,id:mark.id,label:def.label,exportId,phase:mark.phase,phase_label:phase.label,
  execution_scope:'selected_phase_only',continuation:'separate_export',
  stages:nodes.map(n=>({...n,scope:phase.nodes.includes(n.id)?'in_export':mark.phase==='targeted'?(n.id==='coarse_sweep'?'prior_compatible_observations':'not_required_for_library_continuation'):'future_export'})),
  conditions:matrix.conditions.length,replicas_per_condition:matrix.replicas,
  settings:{temperature_K:[...new Set(matrix.conditions.map(c=>c.temperature_K))],reference_type:stage.reference_type,active_types:stage.active_types.slice(),
   ...(mark.phase==='targeted'?{target_at_percent:[stage.sgcStudy.guideLow,stage.sgcStudy.guideHigh]}:{})}};
}
const api={SCHEMA,definitions,order,eligible,apply,selected,manifest};root.SFWorkflowPresets=api;
if(typeof module!=='undefined')module.exports=api;
})(globalThis);
