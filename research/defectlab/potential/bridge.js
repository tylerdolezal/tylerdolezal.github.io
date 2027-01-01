/* Isolated comparison drafts: never replace the active simulation or compiled package. */
(function(){
'use strict';
const root=new URL('../',document.currentScript.src), valid=id=>typeof id==='string'&&/^[a-z0-9-]{12,80}$/i.test(id);
const uid=()=>crypto.randomUUID();
const families={'EAM':{engine:'LAMMPS',description:'Embedded atom method',files:true},'MEAM':{engine:'LAMMPS',description:'Modified embedded atom method',files:true},'ACE / PACE':{engine:'LAMMPS',description:'Atomic cluster expansion',files:true},'MACE':{engine:'ASE / LAMMPS (CPU)',description:'Machine learning'},'CHGNet':{engine:'ASE',description:'Machine learning'},'PFP':{engine:'ASE',description:'Matlantis model'},'Other':{engine:'Custom',description:'Other interatomic model'}};
function db(){return new Promise((resolve,reject)=>{const r=indexedDB.open('simsForge-potential:'+root.pathname,1);r.onupgradeneeded=()=>r.result.createObjectStore('drafts');r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error)})}
async function tx(mode,action){const d=await db();return new Promise((resolve,reject)=>{const t=d.transaction('drafts',mode),s=t.objectStore('drafts');let r;try{r=action(s)}catch(e){t.abort();reject(e)}t.oncomplete=()=>{d.close();resolve(r?.result)};t.onabort=t.onerror=()=>{d.close();reject(t.error||Error('Comparison storage failed'))}})}
const get=id=>valid(id)?tx('readonly',s=>s.get(id)):Promise.resolve(null);
const put=d=>valid(d?.id)?tx('readwrite',s=>s.put(d,d.id)):Promise.reject(Error('Invalid draft'));
function href(page,id){const u=new URL(page,root);if(id)u.searchParams.set('comparison',id);return u.href}
function back(d){const u=new URL(d.returnUrl,root);if(u.origin!==root.origin||!['energy/index.html','simulation/index.html'].some(p=>u.pathname===new URL(p,root).pathname))throw Error('Invalid source workflow');u.searchParams.set('comparison',d.id);return u.href}
function model(family){return {id:uid(),family,identifier:'',files:[],resources:{device:'CPU',nodes:1,ranks:1,threads:1,gpus:0,memory_gb:8,walltime:'01:00:00',concurrency:1}}}
function prior(style,files){const family=/^eam(?:\/|$)/.test(style||'')?'EAM':/^meam/.test(style||'')?'MEAM':/^pace/.test(style||'')?'ACE / PACE':style==='mace'?'MACE':style==='chgnet'?'CHGNet':null;if(!family||!files?.length)return [];return [{...model(family),identifier:style,files:[...files]}]}
function sameContext(prior){const a=new URL(prior),b=new URL(location.href);a.searchParams.delete('comparison');b.searchParams.delete('comparison');a.hash=b.hash='';return a.href===b.href}
async function launch(origin,source,models=[]){if(!['energy','simulation'].includes(origin))throw Error('Invalid source');const previous=await get(new URLSearchParams(location.search).get('comparison'));if(previous?.origin===origin&&sameContext(previous.returnUrl)){previous.source=source;await put(previous);location.href=href('potential/index.html',previous.id);return}const d={id:uid(),schema:'simsforge.potential-comparison.v2',origin,returnUrl:location.href,source,models,execution_enabled:false,distribution:'parallel',created_at:new Date().toISOString()};await put(d);location.href=href('potential/index.html',d.id)}
function stats(d){const energy=d.origin==='energy',source=d.source;const replicas=energy?1:Number(source.design?.studySettings?.replicas)||1;
const conditions=energy?source.cases.length:null;
const kinds=energy?[]:(source.design.logicalWorkflow||source.design.protocol||[]).map(s=>s.kind||'');
const reservoir=kinds.some(k=>/sgc|gcmc|fixed_site_gc|grand/i.test(k));return {conditions:energy?conditions:reservoir?null:1,replicas,models:d.models.length,reservoir,kinds,energy,paths:energy?1:Math.max(1,source.nebPaths?.length||1)}}
function complete(m){return families[m.family]?.files?m.files.length>0:!!(m.identifier.trim()||m.files.length)}
function manifest(d){const s=stats(d);return {schema:d.schema,status:'planning_only',execution_enabled:false,id:d.id,origin:d.origin,source: s.energy?{cases:d.source.cases.map(c=>({id:c.uid,label:c.label,boundary:c.boundary,relax:c.relax,metadata:c.metadata,atom_count:c.structure?.atoms?.length})),relationships:d.source.relationships,stacks:d.source.stacks,settings:d.source.settings,material:d.source.material}:{design:d.source.design,metadata:d.source.metadata,configuration:d.source.configuration?.name,neb_path_count:s.paths},distribution:d.distribution,replicas:s.replicas,conditions:s.conditions,reservoir_calibration_required:s.reservoir,reference_policy:'evaluate_reference_states_independently_per_model',models:d.models.map(m=>({...m,id:m.id,files:m.files.map(f=>({name:f.name,size:f.size,lastModified:f.lastModified}))})),contains_file_payloads:false}}
const current=()=>get(new URLSearchParams(location.search).get('comparison'));
window.SFPotential={families,model,prior,launch,get,put,href,back,stats,complete,manifest,current};
})();
