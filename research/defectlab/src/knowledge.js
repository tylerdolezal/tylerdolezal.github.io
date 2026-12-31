/* Private, device-local scientific records. No network access or implicit publication. */
(function(root){
'use strict';
const schema='simsforge.knowledge-record.v1',librarySchema='simsforge.knowledge-library.v1';
const kinds=new Set(['sgc_calibration','sgc_known','canonical','csro','neb','gc_reference']);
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
const fullModel=m=>{const f=fingerprints(m?.fingerprints);return complete(f)&&typeof m?.family==='string'&&!!m.pair_style&&Array.isArray(m.files)&&m.files.length>0&&m.files.every(n=>typeof n==='string'&&!!f['potentials/'+n])&&Array.isArray(m.atom_type_mapping)&&m.atom_type_mapping.length>0&&m.atom_type_mapping.every(e=>typeof e==='string'&&!!e);};
const labels=['Unverified / archival','Exploratory','Screened','Independently confirmed'];
const vector=(v,keys)=>v&&typeof v==='object'&&Object.keys(v).length===keys.length&&keys.every(k=>Number.isFinite(v[k]));
const fractions=(v,keys)=>vector(v,keys)&&keys.every(k=>v[k]>=0&&v[k]<=1)&&Math.abs(keys.reduce((a,k)=>a+v[k],0)-1)<1e-5;
const finiteMu=(o,keys)=>keys.includes(String(o.reference_type))&&vector(o.delta_mu_eV,keys)&&o.delta_mu_eV[o.reference_type]===0;
const uniqueSeeds=(o,n)=>Array.isArray(o.source?.seeds)&&o.source.seeds.length===n&&o.source.seeds.every(x=>Number.isSafeInteger(x)&&x>0)&&new Set(o.source.seeds).size===n;
const completeReplicas=o=>Number.isSafeInteger(o.replicas)&&o.replicas>0&&o.replicas===o.expected&&uniqueSeeds(o,o.replicas);
const bulkSystem=s=>s?.geometry==='bulk'&&Array.isArray(s.boundary)&&s.boundary.length===3&&s.boundary.every(b=>b==='p'||b===true)&&Number.isSafeInteger(s.atomCount)&&s.atomCount>0;
function knownFractions(o){return Object.fromEntries(Object.entries(o.late_composition_at_percent??{}).map(([k,v])=>[k,Number.isFinite(v?.mean)&&v.n===o.replicas?v.mean/100:NaN]));}
const correlationPolicy='simsforge.sgc-correlated-sampling.v1';
function validCorrelation(e,keys,seeds=null,means=null){
 if(e?.schema!==correlationPolicy||e.reliable!==true||!e.diagnostics||Object.keys(e.diagnostics).length!==keys.length)return false;
 return keys.every(k=>{
  const d=e.diagnostics[k],c=d?.chains;
  if(!d?.reliable||!Number.isFinite(d.rhat)||d.rhat>1.01||d.rhat<0||!Array.isArray(c)||c.length<2||!c.every(q=>q.status==='estimated'&&Number.isFinite(q.ess)&&q.ess>=50&&Number.isFinite(q.g)&&q.g>0&&Number.isFinite(q.mcse)&&q.mcse>=0&&Number.isFinite(q.mean)&&q.mean>=0&&q.mean<=1&&Number.isSafeInteger(q.n)&&q.n>=32&&Math.abs(q.ess-q.n/q.g)<=1e-6*Math.max(1,q.ess)))return false;
  if(seeds&&(c.length!==seeds.length||c.some(q=>!seeds.includes(q.seed))||new Set(c.map(q=>q.seed)).size!==c.length))return false;
  if(means&&Math.abs(c.reduce((a,q)=>a+q.mean,0)/c.length-means[k])>1e-7)return false;
  const se=Math.sqrt(c.reduce((a,q)=>a+q.mcse*q.mcse,0))/c.length;
  return Number.isFinite(d.correlated_standard_error)&&Math.abs(se-d.correlated_standard_error)<1e-8;
 });
}
function validCalibrationEvidence(o,keys){
 const e=o.correlated_sampling;if(e?.schema!==correlationPolicy||!Array.isArray(e.confirmations)||e.confirmations.length<2)return false;
 const seeds=new Set();
 for(const c of e.confirmations){
  if(!Array.isArray(c.seeds)||c.seeds.length<2||new Set(c.seeds).size!==c.seeds.length||c.seeds.some(s=>!Number.isSafeInteger(s)||s<0||seeds.has(s))||!validCorrelation(c,keys)||keys.some(k=>c.diagnostics[k].chains.length!==c.seeds.length))return false;
  c.seeds.forEach(s=>seeds.add(s));
 }
 return true;
}
function confidence(r){
 const result=(level,reason)=>({level,label:labels[level],reason});
 if(!valid(r)||!fullModel(r.model))return result(0,'Complete potential and input fingerprints are required for numeric reuse.');
 const o=r.observations;
 if(r.kind==='gc_reference')return result(0,'Minimized-energy bulk reference; not a composition calibration. Review before manual reuse.');
 if(r.model.initial_relaxation_policy&&(!o.initial_relaxation||o.initial_relaxation.policy!==r.model.initial_relaxation_policy||o.initial_relaxation.status!=='converged'||!o.initial_relaxation.relaxed_structure_sha256))return result(0,'Shared relaxation provenance missing or unconverged.');
 if(r.kind==='sgc_known'){
  const keys=Object.keys(o.delta_mu_eV??{}), x=knownFractions(o);
  if(!['stationarity_screen_pass','execution_verified_only'].includes(r.quality)||!completeReplicas(o)||!finiteMu(o,keys)||keys.length<2||!fractions(x,keys)||!Number.isFinite(o.temperature_K)||o.temperature_K<=0)return result(0,'Incomplete independent replicas or missing/invalid thermodynamic observations.');
  if(r.quality==='stationarity_screen_pass'&&o.replicas>=2&&Array.isArray(o.diagnostics)&&o.diagnostics.length===o.replicas&&new Set(o.diagnostics.map(d=>d.id)).size===o.replicas&&o.diagnostics.every(d=>d.pass===true))return validCorrelation(o.correlated_sampling,keys,o.source.seeds,x)?result(2,'Stationarity and correlated sampling screens passed; equilibrium is not proven.'):result(1,'Legacy or unresolved correlated sampling evidence; exploratory only.');
  return result(1,'Completed independent sampling; stationarity is unestablished. Useful for exploratory discovery only.');
 }
 if(r.kind==='sgc_calibration'){
  const keys=Object.keys(o.delta_mu_eV??{}),tol=o.composition_tolerance;
  if(r.quality!=='composition_confirmed'||!finiteMu(o,keys)||keys.length<2||!fractions(o.target_fractions,keys)||!fractions(o.mean_fractions,keys)||!Number.isFinite(o.temperature_K)||o.temperature_K<=0||!Number.isFinite(tol)||tol<=0||!vector(o.uncertainty_half_width,keys)||!keys.every(k=>o.uncertainty_half_width[k]>=0&&Math.abs(o.mean_fractions[k]-o.target_fractions[k])+o.uncertainty_half_width[k]<=tol+1e-10)||o.relaxation_status!=='converged'||o.calibration_type!=='fixed_volume_frozen_bulk_SGC'||!Number.isSafeInteger(o.confirmations)||o.confirmations<2)return result(0,'Missing confirmed composition, relaxation, uncertainty, or independent confirmation evidence.');
  return validCalibrationEvidence(o,keys)?result(3,'Correlation-aware independent calibration confirmations met the recorded tolerance; equilibrium is not proven.'):result(1,'Legacy calibration confirmation without verified correlation evidence; exploratory only.');
 }
 if(r.kind==='neb')return r.quality==='force_converged'&&Number.isFinite(o.forward_barrier_eV)&&Number.isFinite(o.reverse_barrier_eV)?result(2,'NEB force convergence reported; path and mechanism still require review.'):result(0,'No verified barrier.');
 if(['canonical','csro'].includes(r.kind)&&r.quality==='execution_verified_only'&&completeReplicas(o))return result(1,'Execution verified; no independent physical convergence confirmation recorded.');
 return result(0,'Incomplete or unsupported evidence.');
}
// A reproducibility fingerprint is not a thermodynamic system key. Keep the
// exact potential recipe, initialization commands, mapping and preparation
// policy; a different starting structure is only transferable as guidance.
const STRUCTURE='configuration/structure.data';
const POLICY='isotropic_zero_pressure_cg.v1';
const withoutStructure=m=>{const normalized=model(m);delete normalized.fingerprints[STRUCTURE];return normalized;};
const parentOf=s=>typeof s?.parent==='string'?s.parent.trim().toUpperCase():'';
function compatibility(r,identity,condition){
 const no=reason=>({compatible:false,reason});
 if(!valid(r)||!['sgc_known','sgc_calibration'].includes(r.kind))return no('Not an SGC chemical-potential record.');
 if(!fullModel(r.model)||!fullModel(identity))return no('Incomplete model fingerprints.');
 if(r.model.family!==identity.family||r.model.pair_style!==identity.pair_style)return no('Potential family or pair style differs.');
 if(canonical(r.model.atom_type_mapping)!==canonical(identity.atom_type_mapping))return no('Atom type mapping differs.');
 if(canonical(withoutStructure(r.model))!==canonical(withoutStructure(identity)))return no('Potential files, input commands or relaxation policy differ.');
 const o=r.observations,keys=(condition.active_types??Object.keys(condition.target_fractions??condition.delta_mu_eV??{})).map(String);
 if(!Number.isFinite(condition.temperature_K)||o.temperature_K!==condition.temperature_K)return no('Temperature differs.');
 if(keys.length<2||new Set(keys).size!==keys.length||!finiteMu(o,keys)||!keys.includes(String(condition.reference_type)))return no('Substitutional species or chemical-potential gauge unavailable.');
 if(!bulkSystem(r.system)||!keys.every(k=>r.system.typeMap?.[k]===identity.atom_type_mapping[Number(k)-1]))return no('Not the same mapped, periodic bulk system.');
 if(r.kind==='sgc_known'&&(o.active_atom_count!==o.atom_count||o.atom_count!==r.system.atomCount||!Array.isArray(o.active_types)||canonical(o.active_types.map(String).sort())!==canonical(keys.slice().sort())))return no('Active substitutional pool differs.');
 if(identity.system?.geometry&&identity.system.geometry!=='bulk')return no('Target is not a bulk configuration.');
 if(identity.system&&parentOf(r.system)&&parentOf(identity.system)&&parentOf(r.system)!==parentOf(identity.system))return no('Parent lattice differs.');
 if(r.model.fingerprints[STRUCTURE]===identity.fingerprints[STRUCTURE])return {compatible:true,match:'exact',reason:'Exact model, input fingerprints, active chemistry and temperature match.'};
 // Old or manually imported records without documented preparation cannot
 // be transferred to a regenerated bulk cell. Exact legacy matches still work.
 const target=identity.system,relax=o.initial_relaxation;
 if(identity.initial_relaxation_policy!==POLICY||relax?.policy!==POLICY||relax.status!=='converged'||!(/^[a-f0-9]{64}$/.test(relax.relaxed_structure_sha256??'')))return no('Different structure; shared relaxation provenance is required for transfer.');
 if(!bulkSystem(target)||!parentOf(target)||parentOf(target)!==parentOf(r.system)||!keys.every(k=>target.typeMap?.[k]===r.system.typeMap?.[k]))return no('Different structure; matching parent lattice and periodic mapped bulk metadata are required.');
 return {compatible:true,match:'transferable',reason:'Same potential, active chemistry, parent lattice, temperature and relaxation policy; a different starting/relaxed structure makes predictions exploratory.'};
}
function candidates(records,identity,condition,minLevel=1){
 const keys=(condition.active_types??Object.keys(condition.target_fractions??condition.delta_mu_eV??{})).map(String),ref=String(condition.reference_type);
 const matches=records.flatMap(r=>{const c=confidence(r),match=compatibility(r,identity,condition);if(c.level<minLevel||!match.compatible)return [];
  const o=r.observations,source=r.kind==='sgc_calibration'?o.mean_fractions:knownFractions(o);
  if(!fractions(source,keys))return [];
  const mu=Object.fromEntries(keys.map(k=>[k,o.delta_mu_eV[k]-o.delta_mu_eV[ref]]));
  return [{record:r,level:match.match==='transferable'?Math.min(c.level,1):c.level,sourceLevel:c.level,match:match.match,source,mu}];
 });
 // Reanalyzing an old run can add replica detail without changing its
 // scientific observations. Don't count the old and upgraded records twice.
 const distinct=new Map();
 for(const m of matches){
  const {id,observations,...rest}=m.record,{late_replica_compositions,correlated_sampling,study_intent,...original}=observations;
  const k=canonical({...rest,observations:original});
  if(!distinct.has(k)||m.sourceLevel>distinct.get(k).sourceLevel||m.sourceLevel===distinct.get(k).sourceLevel&&(correlated_sampling&&!distinct.get(k).record.observations.correlated_sampling||late_replica_compositions&&!distinct.get(k).record.observations.late_replica_compositions||study_intent&&!distinct.get(k).record.observations.study_intent&&(!distinct.get(k).record.observations.correlated_sampling||correlated_sampling)&&(!distinct.get(k).record.observations.late_replica_compositions||late_replica_compositions)))distinct.set(k,m);
 }
 return [...distinct.values()];
}
async function identify(p){
 const manual=p.design.potential.manual, entries=[['configuration/structure.data',p.data],['sims_file/potential.mod',p.compiled.files['potential.mod']],['sims_file/initialize.in',p.compiled.files['initialize.in']],...manual.files.map(n=>['potentials/'+n,p.potentialFiles.find(f=>f.name===n)])];
 const hashes=Object.fromEntries(await Promise.all(entries.filter(([,v])=>v!=null).map(async([k,v])=>[k,await hash(v)])));
 const st=p.design.structure??{},meta=p.metadata??{};
 const sourceSystem=system({typeMap:Object.fromEntries(manual.atom_type_mapping.map((e,i)=>[i+1,e])),atomCount:st.atom_count,geometry:meta.geometry,parent:meta.parent,latticeParameterA:meta.lattice_parameter,boundary:st.boundary});
 return {family:'LAMMPS',pair_style:manual.pair_style,files:manual.files,atom_type_mapping:manual.atom_type_mapping,fingerprints:hashes,system:sourceSystem};
}
const model=(m,f={})=>({family:m?.family??'Unknown',pair_style:m?.pair_style??null,files:m?.files??[],atom_type_mapping:m?.atom_type_mapping??[],fingerprints:fingerprints(Object.keys(f).length?f:m?.fingerprints),...(m?.initial_relaxation_policy?{initial_relaxation_policy:m.initial_relaxation_policy}:{})});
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
// A known-run record is content addressed. Enrichment preserves the original
// observations and adds evidence, so do not retain the exact bare duplicate or
// replace an existing enriched record with a later basic import. Snapshot the
// library only once per dashboard session, not once per condition.
async function knownBaseId(r){
 const {id,...fields}=r,{correlated_sampling,...observations}=r.observations;
 return correlated_sampling?hash(canonical({...fields,observations})):id;
}
function knownCapture(storage={all,put,upgrade:(r,base)=>transact('readwrite',o=>{if(!valid(r))throw Error('Invalid knowledge record.');o.put(r);o.delete(base);})}){
 let index=null,queue=Promise.resolve();
 return promise=>{
  // Attach a rejection handler immediately even if a previous storage job is pending.
  const incoming=Promise.resolve(promise).then(value=>({value}),error=>({error}));
  const task=queue.then(async()=>{
   const {value:r,error}=await incoming;if(error)throw error;if(!r)return;
   if(r.kind!=='sgc_known'){await storage.put(r);return;}
   if(!index)index=new Set(await Promise.all((await storage.all()).filter(x=>x.kind==='sgc_known'&&x.observations.correlated_sampling).map(knownBaseId)));
   const base=await knownBaseId(r);
   if(r.observations.correlated_sampling){await storage.upgrade(r,base);index.add(base);}
   else if(!index.has(base))await storage.put(r);
  });
  queue=task.catch(e=>console.warn('Knowledge Library:',e.message));return queue;
 };
}
const numbers=(map,fn)=>Object.fromEntries(Object.entries(map??{}).filter(([k,v])=>Number.isFinite(v)).map(([k,v])=>[k,fn(v)]));
async function calibration(d){
 if(!d.certified||!d.raw)return null;const r=d.raw;
 const m=model(r.energy_model,r.input_sha256);
 return record('sgc_calibration',{quality:'composition_confirmed',model:m,system:system({typeMap:r.element_by_type,atomCount:r.active_atom_count,geometry:r.configuration?.geometry??(r.calibration_type?'bulk':null),parent:r.configuration?.parent,latticeParameterA:r.configuration?.lattice_parameter,boundary:r.cell?.pbc}),
  observations:{study_intent:'calibration',...(d.result?.correlated?{correlated_sampling:{schema:correlationPolicy,confirmations:r.records.slice(-r.required_confirmations).map(q=>({schema:correlationPolicy,reliable:q.sampling_reliable,seeds:q.replica_seeds,diagnostics:q.sampling_diagnostics})),susceptibility_fraction_per_eV:r.best_candidate.susceptibility_fraction_per_eV??null}}:{}),temperature_K:r.temperature_K,reference_type:r.reference_type,target_fractions:r.target_fractions,delta_mu_eV:r.delta_mu_eV,mean_fractions:r.best_candidate.mean_fractions,uncertainty_half_width:r.best_candidate.uncertainty_half_width,composition_tolerance:r.composition_tolerance,relaxation_status:r.initial_relaxation?.status??null,initial_relaxation:r.initial_relaxation??null,calibration_type:r.calibration_type??null,confirmations:r.best_candidate.confirmation_count,move_families:r.move_families??[],lammps_version:r.cell?.lammps_version??null,source:{seed:d.config?.sampling?.seed??null,records:r.records.map(q=>({iteration:q.iteration,delta_mu_eV:q.delta_mu_eV,mean_fractions:q.mean_fractions??null,score:q.max_error_with_uncertainty??null}))}}});
}
async function known(d,q,meta){
 if(!d.valid?.length)return null;
 return record('sgc_known',{quality:q.status==='verified'&&q.diagnostics.every(x=>x.pass)?'stationarity_screen_pass':'execution_verified_only',model:model(d.study?.energy_model??fromMeta(meta??d.metadata)),system:system(d.system),observations:{...(d.study_intent?{study_intent:d.study_intent}:{}),...(d.correlatedEvidence?{correlated_sampling:d.correlatedEvidence}:{}),temperature_K:q.temperature,reference_type:q.reference,delta_mu_eV:q.mu,...(d.discovery?{discovery:d.discovery}:{}),...(d.initialization?{composition_initialization:d.initialization,initialization_reports:d.valid.map(r=>r.result.summary.composition_initialization),move_budgets:d.valid.map(r=>{const q=r.result;return {id:r.id,sgc_attempts:q.families.sgc.attempts[q.n],canonical_attempts:q.families.canonical?.attempts[q.n]??0,active_atom_count:q.summary.active_atom_count};})}:{}),...(d.initial_relaxation?{initial_relaxation:d.initial_relaxation}:{}),late_composition_at_percent:q.composition,late_replica_compositions:d.valid.map(r=>({id:r.id,seed:r.result.summary.seed,at_percent:Object.fromEntries(q.types.map(t=>[t,r.result.late(x=>r.result.compAt(t,x))]))})),late_potential_eV_per_atom:q.potential,diagnostics:q.diagnostics,replicas:q.verified,expected:q.expected,active_types:q.types,active_atom_count:d.s.active_atom_count,atom_count:d.s.atom_count,source:{exportId:d.study?.exportId??null,seeds:d.valid.map(r=>r.result.summary.seed)}}});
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
async function gcReference(r,m,source){
 const ref=r?.gcReference;
 if(!r?.confirmed||ref?.schema!=='simsforge.gc-bulk-reference.v1'||ref.site_seed_warning||!Number.isFinite(ref.E0_eV)||!Number.isFinite(ref.mu_eV))return null;
 const md=m?.configuration??{},d=m?.design??{},energy=model(fromMeta(m));
 if(!fullModel(energy)||!Object.keys(ref.potential_sha256??{}).length||
    !Object.entries(ref.potential_sha256).every(([k,v])=>energy.fingerprints[k]===v)||
    energy.atom_type_mapping[ref.parent_type-1]!==ref.parent_element||
    !energy.atom_type_mapping.includes(ref.interstitial_element))return null;
 if(!energy.files.every(n=>ref.potential_sha256['potentials/'+n]===energy.fingerprints['potentials/'+n])||
    ref.potential_sha256['sims_file/potential.mod']!==energy.fingerprints['sims_file/potential.mod'])return null;
 return record('gc_reference',{quality:'bulk_reference_converged',model:energy,
  system:system({typeMap:Object.fromEntries(energy.atom_type_mapping.map((e,i)=>[i+1,e])),atomCount:d.structure?.atom_count,geometry:md.geometry,parent:md.parent,latticeParameterA:md.lattice_parameter,boundary:d.structure?.boundary}),
  observations:{...ref,gc_sampling:r.gcSampling,source:{exportId:m?.exportId??null,path:source??null}}});
}
function gcReferenceCandidates(records,energy){
 const seen=new Set(), out=[];
 for(const r of records){
  if(!valid(r)||r.kind!=='gc_reference'||r.quality!=='bulk_reference_converged')continue;
  const o=r.observations;
  if(o?.identity?.policy!=='pure-parent-isotropic-cg-4000-v1'||!o.reference_id||!o.evidence_sha256||o.site_seed_warning||seen.has(o.evidence_sha256))continue;
  if(canonical(o.identity.atom_type_mapping)!==canonical(energy.atom_type_mapping)||
     !Object.entries(o.potential_sha256??{}).every(([k,v])=>energy.fingerprints[k]===v))continue;
  const evidence={...o};for(const k of ['temperature_K','concentration','unit','mu_eV','site_fraction','atomic_fraction','gc_sampling','source'])delete evidence[k];
  out.push(evidence);seen.add(o.evidence_sha256);
 }
 return out;
}
function seedFor(records,identity,condition){
 const c=condition.calibration,target=c.target_fractions,ref=c.reference_type;
 const matches=[];
 for(const m of candidates(records,identity,c,2)){
  const {record:r,level,sourceLevel,match,source,mu:base}=m;
  if(!Object.keys(target).every(k=>source[k]>0&&source[k]<1&&target[k]>0&&target[k]<1))continue;
  const distance=Math.max(...Object.keys(target).map(k=>Math.abs(target[k]-source[k])));
  if(distance>0.05)continue;
  const mu=Object.fromEntries(Object.keys(target).map(k=>[k,k==ref?0:base[k]+8.617333262145e-5*c.temperature_K*Math.log(target[k]*source[ref]/(source[k]*target[ref]))]));
  if(Object.values(mu).every(Number.isFinite))matches.push({r,mu,distance,level,sourceLevel,match,source});
 }
 matches.sort((a,b)=>(a.match==='exact'?0:1)-(b.match==='exact'?0:1)||b.sourceLevel-a.sourceLevel||a.distance-b.distance||a.r.id.localeCompare(b.r.id));
 const m=matches[0];return m?{record_id:m.r.id,initial_relaxation_policy:identity.initial_relaxation_policy,fingerprints:fingerprints(identity.fingerprints),temperature_K:c.temperature_K,reference_type:ref,target_fractions:target,delta_mu_eV:m.mu,source_fractions:m.source,source_kind:m.r.kind,confidence_level:m.level,source_confidence_level:m.sourceLevel,match:m.match,source_fingerprints:fingerprints(m.r.model.fingerprints),source_relaxed_structure_sha256:m.r.observations.initial_relaxation?.relaxed_structure_sha256??null,ideal_mixing_adjustment:m.distance>0}:null;
}
// Binary prediction, derived from immutable compatible observations. Equal-weight
// condition means (not inverse-variance weighting): replicate SD is not equilibrium uncertainty.
function cohortKey(m){
 return canonical({model:model(m.record.model),relaxed:m.record.observations.initial_relaxation?.relaxed_structure_sha256??null});
}
function cohorts(eligible){
 const groups=new Map();
 for(const m of eligible){const key=cohortKey(m);if(!groups.has(key))groups.set(key,[]);groups.get(key).push(m);}
 return [...groups.values()];
}
function noEvidence(records,identity,condition){
 const counts=new Map();
 for(const r of records){if(!['sgc_known','sgc_calibration'].includes(r.kind))continue;
  const q=compatibility(r,identity,condition),c=confidence(r),reason=q.compatible?(c.level>=1?'Compatible, but additional measured points are required.':c.reason):q.reason;
  counts.set(reason,(counts.get(reason)??0)+1);
 }
 return 'Need at least two compatible measured Δμ values at '+condition.temperature_K+' K; use prescribed or energy-probe discovery.'+(counts.size?' Library review: '+[...counts.entries()].sort((a,b)=>b[1]-a[1]).map(([r,n])=>n+' × '+r).join(' '):' No saved SGC records were found.');
}
function isotherm(records,identity,condition){
 const sets=cohorts(candidates(records,identity,condition,1));
 if(!sets.length)throw Error(noEvidence(records,identity,condition));
 if(sets.length>1)throw Error('Multiple independently prepared geometries; choose a composition range to select a coherent source isotherm.');
 return fitCohort(sets[0],condition);
}
function fitCohort(eligible,condition,display=false){
 const keys=condition.active_types.map(String),solute=keys.find(k=>k!==String(condition.reference_type));
 if(keys.length!==2||!solute||!keys.includes(String(condition.reference_type)))throw Error('Choose two active species and a reference.');
 const groups=new Map();
 const geometries=new Set(eligible.map(m=>m.record.observations.initial_relaxation?.relaxed_structure_sha256??null));
 if(!display&&geometries.size>1)throw Error('Compatible input records contain different relaxed geometries; resolve the conflicting provenance before guidance.');
 for(const m of eligible){
  const x=m.source[solute],mu=m.mu[solute],o=m.record.observations;
  if(!Number.isFinite(mu)||!Number.isFinite(x))continue;
  const sd=o.late_composition_at_percent?.[solute]?.sd,mcse=validCorrelation(o.correlated_sampling,keys,o.source?.seeds,knownFractions(o))?o.correlated_sampling.diagnostics[solute].correlated_standard_error:null,spread=m.record.kind==='sgc_known'?(mcse??(Number.isFinite(sd)?sd/100:null)):o.uncertainty_half_width?.[solute];
  const at=groups.get(mu)??[];
  at.push({mu,x,level:m.level,source_level:m.sourceLevel,id:m.record.id,spread:Number.isFinite(spread)&&spread>=0?spread:null,spread_kind:m.record.kind==='sgc_known'?(mcse!==null?'correlated_mcse':'replica_sd'):'calibration_half_width',replicas:o.replicas??null,passed:o.diagnostics?.filter(d=>d.pass===true).length??null,source_kind:m.record.kind,...(display?{replica_points:replicaPoints(m.record,solute),campaign:o.source?.exportId??null,geometry:cohortKey(m)}:{}),prediction_target:o.discovery?.target_fraction??null,prediction_solute:String(o.discovery?.active_types?.find(t=>String(t)!==String(o.discovery?.reference_type))??'')});
  groups.set(mu,at);
 }
 const raw=[...groups.values()].flat().sort((a,b)=>a.mu-b.mu||a.id.localeCompare(b.id));
 const points=[...groups.values()].map(g=>{
  const level=display?Math.min(...g.map(m=>m.level)):Math.max(...g.map(m=>m.level)),best=display?g:g.filter(m=>m.level===level);
  const n=m=>display&&m.source_kind==='sgc_known'?m.replicas:1;
  const fitWeight=best.reduce((a,m)=>a+n(m),0);
  return {mu:g[0].mu,x:best.reduce((a,m)=>a+m.x*n(m),0)/fitWeight,level,ids:best.map(m=>m.id),min_x:Math.min(...best.map(m=>m.x)),max_x:Math.max(...best.map(m=>m.x)),...(display?{fitWeight}:{})};
 }).sort((a,b)=>a.mu-b.mu);
 if(!points.length||!display&&points.length<2)throw Error('Need at least two compatible measured Δμ values at '+condition.temperature_K+' K; use prescribed or energy-probe discovery.');
 // Pool adjacent violators (PAVA), weighting each distinct chemical potential equally.
 const blocks=[];
 for(const p of points){
  blocks.push({x:p.x,weight:1,fitWeight:p.fitWeight??1,lower_eV:p.mu,upper_eV:p.mu,level:p.level,ids:p.ids.slice(),min_x:p.min_x,max_x:p.max_x});
  while(blocks.length>1&&blocks.at(-2).x>blocks.at(-1).x+1e-12){
   const b=blocks.pop(),a=blocks.pop(),weight=a.weight+b.weight,fitWeight=a.fitWeight+b.fitWeight;
   blocks.push({x:(a.x*a.fitWeight+b.x*b.fitWeight)/fitWeight,weight,fitWeight,lower_eV:a.lower_eV,upper_eV:b.upper_eV,level:Math.min(a.level,b.level,1),ids:a.ids.concat(b.ids),min_x:Math.min(a.min_x,b.min_x),max_x:Math.max(a.max_x,b.max_x)});
  }
 }
 const fit=blocks.reduce((out,b)=>{
  const a=out.at(-1);
  if(a&&Math.abs(a.x-b.x)<=1e-12){a.upper_eV=b.upper_eV;a.weight+=b.weight;a.fitWeight+=b.fitWeight;a.level=Math.min(a.level,b.level);a.ids.push(...b.ids);a.min_x=Math.min(a.min_x,b.min_x);a.max_x=Math.max(a.max_x,b.max_x);}
  else out.push({...b,ids:b.ids.slice()});
  return out;
 },[]);
 const nonmonotonic=blocks.some(b=>b.weight>1),warnings=[];
 const transferable=eligible.some(m=>m.match==='transferable');
 if(transferable&&!display)warnings.push('Transferred from a different bulk starting configuration. Fixed-volume chemistry may depend on the relaxed volume and ordering; validate the predicted composition in the new cell.');
 if(nonmonotonic)warnings.push('Nonmonotonic observations were pooled; exploratory guidance only. Original observations are retained.');
 if(points.some(p=>p.max_x-p.min_x>0.01))warnings.push('Repeated chemical potentials differ by more than 1 percentage point; independent sampling needs review.');
 if(raw.some(p=>p.source_level===1))warnings.push('Some observations have unresolved or legacy correlation or stationarity evidence; these are exploratory, not equilibrium isotherms.');
 if(!display)for(const b of fit)delete b.fitWeight;
 return {schema:'simsforge.sgc-isotherm.v1',method:display?'replica_weighted_monotonic_piecewise_linear_v1':'monotonic_piecewise_linear_v1',temperature_K:condition.temperature_K,reference_type:condition.reference_type,solute_type:Number(solute),raw,points,fit,nonmonotonic,warnings,match:transferable?'transferable':'exact',source_fingerprints:fingerprints(eligible[0].record.model.fingerprints),source_system:eligible[0].record.system,relaxed_structure_sha256:[...geometries][0]??null};
}
function predict(curve,x){
 const f=curve.fit;
 if(!Number.isFinite(x)||x<f[0].x-1e-9||x>f.at(-1).x+1e-9)throw Error('Requested composition is not bracketed by compatible observations at '+curve.temperature_K+' K; no extrapolation is performed.');
 if(f.length<2)throw Error('Observed compositions do not resolve an inverse isotherm.');
 const exact=f.find(b=>Math.abs(b.x-x)<1e-9);
 if(exact&&exact.upper_eV>exact.lower_eV)throw Error('Target lies on a pooled or flat composition plateau at '+curve.temperature_K+' K; use a prescribed sweep to resolve it.');
 if(curve.nonmonotonic&&f.some(b=>b.weight>1&&x>=b.min_x-1e-9&&x<=b.max_x+1e-9))throw Error('Target crosses an inconsistent pooled composition region at '+curve.temperature_K+' K; use a prescribed sweep to resolve it.');
 let a,b,value;
 if(exact){a=b=exact;value=exact.lower_eV;}
 else{const i=f.findIndex(p=>p.x>x);if(i<1)throw Error('Unable to bracket requested composition.');a=f[i-1];b=f[i];value=a.upper_eV+(b.lower_eV-a.upper_eV)*(x-a.x)/(b.x-a.x);}
 const gap=b.x-a.x,warnings=[...curve.warnings];
 if(gap>=0.1)warnings.push('Sparse bracket: neighboring measured compositions differ by '+(100*gap).toFixed(1)+' percentage points.');
 return {target_fraction:x,delta_mu_eV:value,lower_eV:a.upper_eV,upper_eV:b.lower_eV,lower_fraction:a.x,upper_fraction:b.x,composition_gap_at_percent:100*gap,confidence_level:Math.min(a.level,b.level,curve.nonmonotonic?1:3),source_record_ids:[...new Set([...a.ids,...b.ids])],warnings};
}
function guideRange(records,identity,condition,low,high){
 if(!(low>=0&&high<=1&&low<high))throw Error('Choose a binary composition interval.');
 const sets=cohorts(candidates(records,identity,condition,1)),viable=[],failures=[];
 for(const cohort of sets)try{
  const curve=fitCohort(cohort,condition),a=predict(curve,low),b=predict(curve,high);
  if(!(b.delta_mu_eV>a.delta_mu_eV))throw Error('Observed composition interval does not resolve a Δμ range.');
  // Verify every generated target so we choose a source that resolves the
  // entire requested sweep, never mix separately relaxed geometries.
  const n=Number.isInteger(condition.points)&&condition.points>=2&&condition.points<=100?condition.points:2;
  const predictions=Array.from({length:n},(_,i)=>predict(curve,i===n-1?high:low+(high-low)*i/(n-1)));
  if(predictions.some((p,i)=>i&&p.delta_mu_eV<=predictions[i-1].delta_mu_eV))throw Error('Predicted Δμ conditions are not distinct and increasing.');
  viable.push({curve,a,b,gap:Math.max(...predictions.map(p=>p.composition_gap_at_percent)),confidence:Math.min(...predictions.map(p=>p.confidence_level))});
 }catch(e){failures.push(e.message);}
 if(!viable.length)throw Error(sets.length?'No single compatible source geometry brackets and resolves the requested range at '+condition.temperature_K+' K. '+[...new Set(failures)].join(' '):noEvidence(records,identity,condition));
 viable.sort((a,b)=>(a.curve.match==='exact'?0:1)-(b.curve.match==='exact'?0:1)||b.confidence-a.confidence||a.gap-b.gap||b.curve.points.length-a.curve.points.length||a.curve.raw[0].id.localeCompare(b.curve.raw[0].id));
 const {curve,a,b}=viable[0];
 if(sets.length>1)curve.warnings.push('Selected one of '+sets.length+' independent source geometries that covers this interval; their observations were not pooled.');
 if(!(b.delta_mu_eV>a.delta_mu_eV))throw Error('Observed composition interval does not resolve a Δμ range.');
 return {lower_eV:a.delta_mu_eV,upper_eV:b.delta_mu_eV,observed_points:curve.points,confidence_level:Math.min(...curve.points.map(p=>p.level),curve.nonmonotonic?1:3),method:'observed_composition_interpolation',prediction_method:curve.method,target_fractions:[low,high],warnings:curve.warnings,match:curve.match,source_fingerprints:curve.source_fingerprints,source_system:curve.source_system,relaxed_structure_sha256:curve.relaxed_structure_sha256,curve};
}
// The viewer pools campaigns by documented physical conditions, not by the
// randomized starting atom positions. Strict geometry cohorts above remain
// unchanged for automated discovery/calibration; different geometries may
// be compared visually but do not establish a common fixed-volume ensemble.
function viewerKey(r,condition){
 const s=r.system,parent=parentOf(s),a=s.latticeParameterA;
 const physical=parent&&Number.isFinite(a)&&a>0?{parent,atoms:s.atomCount,latticeParameterA:a,boundary:['p','p','p']}:
  {structure:r.model.fingerprints[STRUCTURE],parent,atoms:s.atomCount,latticeParameterA:a??null};
 return canonical({model:withoutStructure(r.model),condition,physical});
}
function isothermGroups(records){
 const groups=new Map();
 for(const r of records){
  if(!['sgc_known','sgc_calibration'].includes(r.kind)||confidence(r).level<1)continue;
  const o=r.observations,types=Object.keys(o.delta_mu_eV??{}).map(Number).sort((a,b)=>a-b);
  if(types.length!==2)continue;
  const condition={active_types:types,reference_type:types[1],temperature_K:o.temperature_K};
  if(!compatibility(r,r.model,condition).compatible)continue;
  const key=viewerKey(r,condition);
  if(!groups.has(key))groups.set(key,{key,identity:r.model,condition,records:[],system:r.system});
  groups.get(key).records.push(r);
 }
 return [...groups.values()].sort((a,b)=>a.identity.atom_type_mapping.join(',').localeCompare(b.identity.atom_type_mapping.join(','))||a.identity.files.join(',').localeCompare(b.identity.files.join(','))||a.condition.temperature_K-b.condition.temperature_K||a.key.localeCompare(b.key));
}
// Legacy records contain only the mean and SD. Never invent their replica
// values. New observations include late-half means and their original seeds.
function replicaPoints(r,solute){
 const o=r.observations,rows=o.late_replica_compositions;
 if(r.kind!=='sgc_known'||!Array.isArray(rows)||rows.length!==o.replicas)return [];
 const seeds=new Set(o.source?.seeds??[]),seen=new Set(),keys=Object.keys(o.delta_mu_eV);
 for(const v of rows){
  if(!v||!seeds.has(v.seed)||seen.has(v.seed)||!fractions(Object.fromEntries(keys.map(k=>[k,v.at_percent?.[k]/100])),keys))return [];
  seen.add(v.seed);
 }
 if(keys.some(k=>Math.abs(rows.reduce((a,v)=>a+v.at_percent[k],0)/rows.length-o.late_composition_at_percent[k].mean)>1e-6))return [];
 return rows.map(v=>({id:v.id,seed:v.seed,x:v.at_percent[solute]/100}));
}
function displayIsotherm(group){
 const condition=group.condition,solute=condition.active_types.find(t=>t!==condition.reference_type);
 // Self-check each record against its own exact identity, then enforce the
 // shared viewer signature. Never weaken the existing candidates/guideRange.
 const eligible=group.records.filter(r=>viewerKey(r,condition)===group.key).flatMap(r=>candidates([r],r.model,condition,1));
 const unique=[],seenIds=new Set(),seenSeeds=new Set(),seenObservations=new Set();
 let skipped=0;
 // Reanalysis can upgrade a legacy aggregate to detailed replica means.
 // Prefer complete detail, then higher confidence; avoid counting shared
 // seeds within the same source geometry and thermodynamic condition twice.
 eligible.sort((a,b)=>replicaPoints(b.record,solute).length-replicaPoints(a.record,solute).length||b.sourceLevel-a.sourceLevel||Number(!!b.record.observations.study_intent)-Number(!!a.record.observations.study_intent)||a.record.id.localeCompare(b.record.id));
 for(const m of eligible){
  const r=m.record,o=r.observations,{id,...rest}=r,{study_intent,...observations}=o,observationKey=canonical({...rest,observations});
  const keys=r.kind==='sgc_known'?o.source.seeds.map(seed=>canonical([cohortKey(m),m.mu[solute],seed])):[];
  if(seenIds.has(r.id)||seenObservations.has(observationKey)||keys.some(k=>seenSeeds.has(k))){skipped++;continue;}
  seenIds.add(r.id);seenObservations.add(observationKey);keys.forEach(k=>seenSeeds.add(k));unique.push(m);
 }
 if(!unique.length)throw Error('No compatible observations.');
 const geometryCount=new Set(unique.map(cohortKey)).size;
 const mixed=geometryCount>1;
 if(mixed)for(const m of unique){m.level=1;m.match='transferable';}
 const curve=fitCohort(unique,condition,true);
 curve.mixed_geometries=mixed;
 curve.geometry_count=geometryCount;
 curve.campaign_count=new Set(unique.map(m=>m.record.observations.source?.exportId).filter(Boolean)).size;
 if(mixed)curve.warnings.unshift('Combined visualization of '+geometryCount+' separately prepared geometries. The fit is exploratory: relaxed volumes, shapes and ordering may differ. Automated guidance still requires one coherent geometry.');
 if(skipped)curve.warnings.unshift(skipped+' duplicate or seed-overlapping record(s) excluded from the fit and scatter to avoid double-counting. Original library records are retained.');
 return curve;
}
const api={schema,librarySchema,identify,model,system,hash,record,all,put,remove,importRecords,saveQuiet,knownCapture,calibration,known,canonicalMC,csro,neb,gcReference,gcReferenceCandidates,confidence,compatibility,candidates,seedFor,guideRange,isotherm,predict,isothermGroups,displayIsotherm};
root.SFKnowledge=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);



