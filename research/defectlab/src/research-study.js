/* Manifest shared by Simulation Designer and the local Job Builder. */
(function(root){
'use strict';
const mc=new Set(['canonical_swap','sgc_transmute','fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc']);
const canon='canonical_swap', MAX_SEED=2147483646, MAX_CSRO_ATOMS=8192;
const def=()=>({intent:'diagnostics',replicas:1,seed:47291,pair:[],shell:1,burnInSweeps:20,sampleEverySweeps:1});
const integer=(x,min,max)=>Number.isSafeInteger(x)&&x>=min&&x<=max;
const stageId=i=>String(i+1).padStart(3,'0');
const mapping=d=>Object.fromEntries((d?.potential?.manual?.atom_type_mapping??[]).map((e,i)=>[i+1,e]).filter(([,e])=>typeof e==='string'&&/^[A-Z][a-z]?$/.test(e)));
const eligible=d=>Array.isArray(d?.protocol)&&d.protocol.some(s=>mc.has(s.kind))&&d.protocol.every(s=>mc.has(s.kind)||['minimization','dynamics','equilibration','annealing','relaxation','loading'].includes(s.kind));
function validate(p){
 const s=p?.studySettings;
 if(s==null)return [];
 if(!s||!['diagnostics','csro'].includes(s.intent)||!integer(s.replicas,1,20)||!integer(s.seed,1,MAX_SEED))return ['Enter 1–20 replicas and a positive integer base seed below 2147483647.'];
 if(p.quickStart||p.nebPaths||p.design?.protocol?.some(q=>q.kind==='neb'))return ['Research study settings are currently available for non-NEB Custom Build jobs only.'];
 if(s.replicas>1&&!eligible(p.design))return ['Independent replicas currently support protocols containing Python Monte Carlo; native-only MD and NEB are not yet supported.'];
 try{(root.SFSGCStudy??(typeof module!=='undefined'?require('./sgc-study.js'):null))?.make(p.design,p.metadata,s)}catch(e){return [e.message];}
 if(s.intent!=='csro')return [];
 const meta=p.metadata,d=p.design,proto=d?.protocol??[], m=mapping(d), n=d?.structure?.atom_count;
 if(meta?.geometry!=='bulk'||!['FCC','BCC'].includes(meta.parent)||!Number.isFinite(meta.lattice_parameter)||meta.lattice_parameter<=0||
    d?.structure?.boundary?.join(' ')!=='p p p'||!integer(n,1,MAX_CSRO_ATOMS)||
    (meta.count!=null&&meta.count!==n)||meta?.mechanical?.enabled)
  return ['CSRO preview supports 3D periodic FCC or BCC bulk from crystalLab, with up to '+MAX_CSRO_ATOMS+' atoms.'];
 if(!proto.length||proto.at(-1)?.kind!==canon||!proto.slice(0,-1).every(q=>q.kind==='minimization'))
  return ['CSRO requires one final canonical MC stage, with only optional minimization before it.'];
 const step=proto.at(-1), allowed=step.swap_types;
 if(step.site_permissions)return ['The runtime CSRO objective is unavailable for site-aware MC. Use the Data Analyzer for supported host-only structures.'];
 if(!Array.isArray(s.pair)||s.pair.length!==2||s.pair[0]===s.pair[1]||!s.pair.every(t=>integer(t,1,10000)&&m[t]&&allowed?.includes(t))||m[s.pair[0]]===m[s.pair[1]])
  return ['Choose two distinct species matching the canonical swap types.'];
 if(!integer(s.shell,1,3)||!integer(s.burnInSweeps,0,1000000)||!(s.sampleEveryAttempts==null?integer(s.sampleEverySweeps,1,1000000):integer(s.sampleEveryAttempts,1,1000000)))
  return ['Choose shell 1–3, a nonnegative integer burn-in, and positive sampling cadence.'];
 const stride=s.sampleEveryAttempts??s.sampleEverySweeps*n,first=s.burnInSweeps*n+stride;
 if(!integer(step.attempts,1,Number.MAX_SAFE_INTEGER)||first>step.attempts)
  return ['The MC stage is too short for a post-burn-in CSRO sample at this cadence. One sweep is '+n+' attempted moves.'];
 if(Math.floor((step.attempts-first)/stride)+1>100000)
  return ['Choose a coarser CSRO cadence to keep the study below 100,001 samples per replica.'];
 return [];
}
function create(p,exportId){
 if(!p?.studySettings)return null;
 const errors=validate(p);if(errors.length)throw Error(errors.join(' '));
 if(typeof exportId!=='string'||!/^[A-Za-z0-9_-]{1,120}$/.test(exportId))throw Error('Invalid research export ID.');
 const s=p.studySettings,d=p.design,meta=p.metadata,seeded=eligible(d),study={schema:'simsforge.research-study.v1',exportId,
  execution:seeded?'seeded_replicas':'single_job',
  objective:{id:s.intent},system:{typeMap:mapping(d),atomCount:d.structure.atom_count,boundary:d.structure.boundary,
   geometry:meta?.geometry??null,parent:meta?.parent??null,latticeParameterA:meta?.lattice_parameter??null},
  replicas:Array.from({length:s.replicas},(_,i)=>({id:'R'+String(i+1).padStart(2,'0'),seed:seeded?1+((s.seed-1+i*7919)%MAX_SEED):null})),
  protocol:d.protocol.map((q,i)=>({id:stageId(i),kind:q.kind,
   ...(mc.has(q.kind)?{attempts:q.attempts,temperatureK:q.temperature_K,...(q.delta_mu_eV?{deltaMuEV:q.delta_mu_eV,referenceType:q.reference_type,activeTypes:q.active_types}:{})}:{}),
   ...(q.ensemble?{ensemble:q.ensemble}:{}),outputs:(q.tokens??[]).map(t=>t.kind)
  }))};
 if(s.intent==='csro')Object.assign(study.objective,{stageId:stageId(d.protocol.length-1),observable:'Warren–Cowley short-range order',
  pair:s.pair.slice(),shell:s.shell,burnInSweeps:s.burnInSweeps,...(s.sampleEveryAttempts==null?{sampleEverySweeps:s.sampleEverySweeps}:{sampleEveryAttempts:s.sampleEveryAttempts})});
 return study;
}
const api={defaults:def,validate,create,mapping,eligible};root.SFResearchStudy=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
