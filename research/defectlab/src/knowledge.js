/* Private, device-local scientific records. No network access or implicit publication. */
(function(root){
'use strict';
const schema='simsforge.knowledge-record.v1',librarySchema='simsforge.knowledge-library.v1';
const kinds=new Set(['sgc_calibration','sgc_known','canonical','csro','neb']);
const stable=o=>Array.isArray(o)?o.map(stable):o&&typeof o==='object'?Object.fromEntries(Object.keys(o).sort().map(k=>[k,stable(o[k])])):o;
const canonical=o=>JSON.stringify(stable(o));
async function hash(value){
 const bytes=typeof value==='string'?new TextEncoder().encode(value):new Uint8Array(await value.arrayBuffer());
 const crypto=root.crypto??(typeof module!=='undefined'?require('node:crypto').webcrypto:null);
 if(!crypto?.subtle)throw Error('Secure hashing is unavailable; use the HTTPS website.');
 return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),v=>v.toString(16).padStart(2,'0')).join('');
}
const fingerprintKeys=k=>k==='configuration/structure.data'||k==='sims_file/potential.mod'||k==='sims_file/initialize.in'||k.startsWith('potentials/');
const fingerprints=o=>Object.fromEntries(Object.entries(o??{}).filter(([k,v])=>fingerprintKeys(k)&&typeof v==='string'&&/^[a-f0-9]{64}$/.test(v)));
const complete=f=>!!f['configuration/structure.data']&&!!f['sims_file/potential.mod']&&!!f['sims_file/initialize.in']&&Object.keys(f).some(k=>k.startsWith('potentials/'));
async function identify(p){
 const manual=p.design.potential.manual, entries=[['configuration/structure.data',p.data],['sims_file/potential.mod',p.compiled.files['potential.mod']],['sims_file/initialize.in',p.compiled.files['initialize.in']],...manual.files.map(n=>['potentials/'+n,p.potentialFiles.find(f=>f.name===n)])];
 const hashes=Object.fromEntries(await Promise.all(entries.filter(([,v])=>v!=null).map(async([k,v])=>[k,await hash(v)])));
 return {family:'LAMMPS',pair_style:manual.pair_style,files:manual.files,atom_type_mapping:manual.atom_type_mapping,fingerprints:hashes};
}
const model=(m,f={})=>({family:m?.family??'Unknown',pair_style:m?.pair_style??null,files:m?.files??[],atom_type_mapping:m?.atom_type_mapping??[],fingerprints:fingerprints(Object.keys(f).length?f:m?.fingerprints)});
const fromMeta=m=>m?.energy_model??(m?.design?.potential?.manual?{family:'LAMMPS',...m.design.potential.manual}:null);
const system=(s={})=>({typeMap:s.typeMap??{},atomCount:s.atomCount??null,geometry:s.geometry??null,parent:s.parent??null,latticeParameterA:s.latticeParameterA??null,boundary:s.boundary??null});
async function record(kind,fields){
 const r={schema,kind,...fields};
 const id=await hash(canonical(r));return {...r,id};
}
function valid(r){
 return r?.schema===schema&&kinds.has(r.kind)&&typeof r.id==='string'&&/^[a-f0-9]{64}$/.test(r.id)&&r.model&&r.system&&r.observations&&typeof r.quality==='string'&&JSON.stringify(r).length<1000000;
}
function db(){
 return new Promise((resolve,reject)=>{
  if(!root.indexedDB)return reject(Error('Device-local database unavailable.'));
  const q=root.indexedDB.open('simsforge-knowledge-v1',1);
  q.onupgradeneeded=()=>q.result.createObjectStore('records',{keyPath:'id'});q.onsuccess=()=>resolve(q.result);q.onerror=()=>reject(q.error);
 });
}
async function transact(mode,fn){
 const d=await db();return new Promise((resolve,reject)=>{
  const t=d.transaction('records',mode),o=t.objectStore('records');let q;
  try{q=fn(o)}catch(e){d.close();reject(e);return}
  t.oncomplete=()=>{d.close();resolve(q?.result)};t.onerror=t.onabort=()=>{d.close();reject(t.error??Error('Library transaction failed.'))};
 });
}
const all=()=>transact('readonly',o=>o.getAll());
const put=r=>{if(!valid(r))throw Error('Invalid knowledge record.');return transact('readwrite',o=>o.put(r))};
const remove=id=>transact('readwrite',o=>o.delete(id));
async function importRecords(text){
 const x=JSON.parse(text);
 if(x?.schema!==librarySchema||!Array.isArray(x.records)||x.records.length>10000)throw Error('Invalid knowledge library.');
 for(const r of x.records){if(!valid(r))throw Error('Invalid record.');const {id,...rest}=r;if(await hash(canonical(rest))!==id)throw Error('Record checksum mismatch.');}
 await transact('readwrite',o=>{for(const r of x.records)o.put(r)});return x.records.length;
}
async function capture(r){if(r)await put(r);}
function saveQuiet(promise){Promise.resolve(promise).then(capture).catch(e=>console.warn('Knowledge Library:',e.message));}
const numbers=(map,fn)=>Object.fromEntries(Object.entries(map??{}).filter(([k,v])=>Number.isFinite(v)).map(([k,v])=>[k,fn(v)]));
async function calibration(d){
 if(!d.certified||!d.raw)return null;const r=d.raw;
 const m=model(r.energy_model,r.input_sha256);
 return record('sgc_calibration',{quality:'composition_confirmed',model:m,system:system({typeMap:r.element_by_type,atomCount:r.active_atom_count,geometry:r.configuration?.geometry??(r.calibration_type?'bulk':null),parent:r.configuration?.parent,latticeParameterA:r.configuration?.lattice_parameter,boundary:r.cell?.pbc}),
  observations:{temperature_K:r.temperature_K,reference_type:r.reference_type,target_fractions:r.target_fractions,delta_mu_eV:r.delta_mu_eV,mean_fractions:r.best_candidate.mean_fractions,uncertainty_half_width:r.best_candidate.uncertainty_half_width,composition_tolerance:r.composition_tolerance,relaxation_status:r.initial_relaxation?.status??null,calibration_type:r.calibration_type??null,confirmations:r.best_candidate.confirmation_count,move_families:r.move_families??[],lammps_version:r.cell?.lammps_version??null,source:{seed:d.config?.sampling?.seed??null,records:r.records.map(q=>({iteration:q.iteration,delta_mu_eV:q.delta_mu_eV,mean_fractions:q.mean_fractions??null,score:q.max_error_with_uncertainty??null}))}}});
}
async function known(d,q,meta){
 if(!d.valid?.length)return null;
 return record('sgc_known',{quality:q.status==='verified'&&q.diagnostics.every(x=>x.pass)?'stationarity_screen_pass':'execution_verified_only',model:model(d.study?.energy_model??fromMeta(meta??d.metadata)),system:system(d.system),observations:{temperature_K:q.temperature,reference_type:q.reference,delta_mu_eV:q.mu,late_composition_at_percent:q.composition,late_potential_eV_per_atom:q.potential,diagnostics:q.diagnostics,replicas:q.verified,expected:q.expected,active_types:q.types,active_atom_count:d.s.active_atom_count,atom_count:d.s.atom_count,source:{exportId:d.study?.exportId??null,seeds:d.valid.map(r=>r.result.summary.seed)}}});
}
function canonicalData(data){
 const {g,rows}=data,valid=rows.filter(r=>r.eligible);
 if(!valid.length)return null;
 const summaries=valid.map(r=>r.result.summary);
 return {quality:'execution_verified_only',model:model(fromMeta(g.ctx?.meta)??g.ctx?.study?.energy_model),system:system(data.system),observations:{temperature_K:summaries[0].temperature_K,composition_counts:summaries[0].type_populations_final,source:{exportId:g.ctx?.study?.exportId??null,stage:g.stage,seeds:summaries.map(s=>s.seed)},replicas:valid.length,expected:rows.length,final_energy_eV_per_atom:summaries.map(s=>s.final_energy_eV/s.atom_count),acceptance_fraction:summaries.map(s=>Number.isFinite(s.accepted_swaps)?s.accepted_swaps/s.attempts:null)}};
}
async function canonicalMC(data){const f=canonicalData(data);return f?record('canonical',f):null;}
async function csro(data,settings,values){
 const f=data.rows&&data.g?.ctx?canonicalData(data):null;if(!f||!values.length)return null;
 return record('csro',{...f,observations:{...f.observations,settings,final_pairs:values}});
}
async function neb(r,m,source){
 if(!r?.confirmed)return null;const d=m?.design??{},c=m?.configuration??{};
 return record('neb',{quality:'force_converged',model:model(fromMeta(m)),system:system({typeMap:Object.fromEntries((d.potential?.manual?.atom_type_mapping??[]).map((e,i)=>[i+1,e])),atomCount:d.structure?.atom_count,geometry:c.geometry,parent:c.parent,latticeParameterA:c.lattice_parameter,boundary:d.structure?.boundary}),observations:{source:{exportId:m?.exportId??null,path:r.path??source??null},grain_boundary:c.polylab??c.grain_boundary??c.gb??null,forward_barrier_eV:r.forward,reverse_barrier_eV:r.reverse,force_tolerance_eV_A:r.tol,profile:r.points.map(p=>({coordinate:p.x,energy_eV:p.y})),path_metadata:(m?.neb_plan?.paths??[]).find(p=>p.id===r.path)?.plan??m?.neb_plan??c.diffusion_seed??null}});
}
function seedFor(records,identity,condition){
 const f=fingerprints(identity.fingerprints);
 if(!complete(f))return null;
 const c=condition.calibration, target=c.target_fractions,ref=c.reference_type;
 const matches=[];
 for(const r of records){
  if(!valid(r)||canonical(fingerprints(r.model.fingerprints))!==canonical(f))continue;
  const o=r.observations;
  if(o.temperature_K!==c.temperature_K||o.reference_type!==ref||o.delta_mu_eV?.[ref]!==0||Object.keys(o.delta_mu_eV??{}).length!==Object.keys(target).length||!Object.keys(target).every(k=>Number.isFinite(o.delta_mu_eV[k])))continue;
  const calibrated=r.kind==='sgc_calibration'&&r.quality==='composition_confirmed'&&o.relaxation_status==='converged'&&o.calibration_type==='fixed_volume_frozen_bulk_SGC'&&o.confirmations>=2;
  const known=r.kind==='sgc_known'&&r.quality==='stationarity_screen_pass'&&o.replicas>=2&&o.replicas===o.expected&&r.system.geometry==='bulk'&&o.active_atom_count===o.atom_count;
  if(!calibrated&&!known)continue;
  const source=calibrated?o.target_fractions:Object.fromEntries(Object.entries(o.late_composition_at_percent??{}).map(([k,v])=>[k,v.mean/100]));
  if(Object.keys(source).length!==Object.keys(target).length||!Object.keys(target).every(k=>source[k]>0&&source[k]<1))continue;
  const distance=Math.max(...Object.keys(target).map(k=>Math.abs(target[k]-source[k])));
  if(distance>0.05)continue;
  // Ideal entropy correction is a seed only, not interpolation of a calibrated curve.
  const mu=Object.fromEntries(Object.keys(target).map(k=>[k,k==ref?0:o.delta_mu_eV[k]+8.617333262145e-5*c.temperature_K*Math.log(target[k]*source[ref]/(source[k]*target[ref]))]));
  if(Object.values(mu).every(Number.isFinite))matches.push({r,mu,distance,calibrated,source});
 }
 matches.sort((a,b)=>Number(b.calibrated)-Number(a.calibrated)||a.distance-b.distance||a.r.id.localeCompare(b.r.id));
 const m=matches[0];return m?{record_id:m.r.id,fingerprints:f,temperature_K:c.temperature_K,reference_type:ref,target_fractions:target,delta_mu_eV:m.mu,source_fractions:m.source,source_kind:m.r.kind,ideal_mixing_adjustment:m.distance>0}:null;
}
const api={schema,librarySchema,identify,model,system,hash,record,all,put,remove,importRecords,saveQuiet,calibration,known,canonicalMC,csro,neb,seedFor};
root.SFKnowledge=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
