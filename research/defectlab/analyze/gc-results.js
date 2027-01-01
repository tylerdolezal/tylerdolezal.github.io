/* Fixed-site GC and combined ensembles: condition-aware result grouping. */
(function(root){
'use strict';
const kinds=['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc'];
const known=k=>kinds.includes(k),path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const dir=p=>p.slice(0,p.lastIndexOf('/')+1),name=p=>p.slice(p.lastIndexOf('/')+1);
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
const near=(a,b)=>Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=Math.max(1e-7,1e-11*Math.abs(a),1e-11*Math.abs(b));
async function json(f){if(!f)return null;check(f.size<=8*1024*1024,'Metadata too large.');return JSON.parse(await f.text());}
const label=k=>({'fixed_site_gcmc':'GC-MC','hybrid_c_gcmc':'C + GC-MC','hybrid_sgc_gcmc':'SGC + GC-MC','hybrid_c_sgc_gcmc':'C + SGC + GC-MC'})[k]??'GC-MC';
async function discover(files){
 const index=new Map(),folders=new Map(),claimed=new Set(),sets=[],groups=new Map();
 for(const f of files){const p=path(f);if(!p||p.includes('\\')||p.split('/').some(k=>!k||k==='.'||k==='..'))continue;index.set(p,f);const d=dir(p);if(!folders.has(d))folders.set(d,new Map());folders.get(d).set(name(p),f);}
 function add(base,conditions,stage,manifest=null){const set={kind:'gc-dashboard',base,conditions,stage,manifest,index,folders,title:(base.replace(/\/$/,'')||'Selected files')+' · GC-MC'+(stage?' · stage '+stage:'')};sets.push(set);return set;}
 for(const [p,f] of index)if(name(p)==='gc-study.json'&&!/(^|\/)configuration\//.test(p)){
  const m=await json(f);if(m?.schema!=='simsforge.gc-study.v1')continue;
  check(Array.isArray(m.conditions)&&m.conditions.length>=1&&m.conditions.length<=100&&Number.isInteger(m.replicas)&&m.replicas>=1&&m.replicas<=20&&m.conditions.every((c,i)=>c.id==='C'+String(i+1).padStart(3,'0')),'Invalid GC study manifest.');
  add(dir(p),m.conditions.map(c=>({...c,base:dir(p)+'conditions/'+c.id+'/',study:c.researchStudy,replicaCount:m.replicas,entries:[]})),String(m.stageId),m);
 }
 function studyGroup(base,stage,study=null){
  const key=base+'::'+stage;if(groups.has(key))return groups.get(key);
  const c={id:'C001',base,study,entries:[]};add(base,[c],stage);groups.set(key,c);return c;
 }
 // Research-study manifests retain expected replicas, even if no history completed.
 for(const [p,f] of index)if(name(p)==='research-study.json'&&!/(^|\/)configuration\//.test(p)){
  const study=await json(f);if(study?.schema!=='simsforge.research-study.v1')continue;
  if(sets.some(set=>set.manifest&&set.conditions.some(c=>c.base===dir(p))))continue;
  for(const stage of study.protocol??[])if(known(stage.kind))studyGroup(dir(p),String(stage.id),study);
 }
 for(const [p,f] of index)if(name(p)==='summary.json'){
  let s;try{s=await json(f);}catch{continue;}if(!known(s?.kind)||s.schema!=='simsforge.mc-stage-summary.v1')continue;
  const d=dir(p),m=d.match(/^(.*?)(?:replicas\/(R\d+)\/)?mc_(\d+)\/$/),base=m?m[1]:d,stage=m?m[3]:String(s.id);
  let c=sets.find(set=>set.manifest&&set.stage===stage&&set.conditions.some(c=>c.base===base))?.conditions.find(c=>c.base===base);
  if(!c)c=studyGroup(base,stage);
  c.entries.push({id:m?.[2]||'R01',dir:d});
  for(const file of ['summary.json','history.csv','moves.csv'])claimed.add(d+file);
 }
 return {sets,remaining:files.filter(f=>!claimed.has(path(f)))};
}
function parse(text,s){
 if(s.history_schema)return root.SFScientificHistory.parse(text,s);
 // Older full-audit logs retain the accepted state after every attempt.
 // Verify their energy and occupancy transitions before reducing to the exact-history representation.
 const lines=text.trimEnd().split(/\r?\n/),head=lines.shift().replace(/^\uFEFF/,'').split(','),ix=Object.fromEntries(head.map((k,i)=>[k,i]));
 const hybrid=s.kind!=='fixed_site_gcmc',cols=['attempt','decision','state_E_eV',...(hybrid?['move_family','old_type','proposed_type','proposal','site_id']:['proposal','site_id'])];
 check(new Set(head).size===head.length&&[...cols,'N_before','N_after','delta_E_eV'].every(k=>Object.hasOwn(ix,k)),'Unsupported GC move-log columns.');
 let U=s.initial_energy_eV,N=s.initial_interstitials;const counts={...s.type_populations_initial};
 const records=[cols.join(',')];for(const [i,line] of lines.entries()){
  const cells=line.split(','),r=k=>cells[ix[k]],ok=r('decision')==='accepted',family=hybrid?r('move_family'):'gcmc';
  const u=Number(r('state_E_eV')),before=Number(r('N_before')),after=Number(r('N_after')),delta=Number(r('delta_E_eV')),dn=family==='gcmc'?(r('proposal')==='insert'?1:-1):0;
  check(cells.length===head.length&&[r('state_E_eV'),r('N_before'),r('N_after')].every(v=>v.trim()!=='')&&near(u,U+(ok?delta:0))&&before===N&&after===N+(ok?dn:0),'Legacy GC state or population transition disagrees at attempt '+(i+1)+'.');
  if(hybrid){
   const old=Number(r('old_type')),next=Number(r('proposed_type')),work=family==='gcmc'?dn*s.mu_eV:family==='sgc'?s.delta_mu_eV?.[next]-s.delta_mu_eV?.[old]:0;
   if(Object.hasOwn(ix,'chemical_work_eV'))check(r('chemical_work_eV').trim()!==''&&near(Number(r('chemical_work_eV')),work),'Legacy chemical work disagrees at attempt '+(i+1)+'.');
   if(family!=='gcmc'){
    if(family==='sgc'&&ok){counts[old]--;counts[next]++;}
    if(Object.hasOwn(ix,'old_type_count_after'))check(Number(r('old_type_count_after'))===counts[old]&&Number(r('proposed_type_count_after'))===counts[next],'Legacy host population disagrees at attempt '+(i+1)+'.');
   }
  }
  U=u;N=after;records.push(cols.map(k=>k==='state_E_eV'&&!ok?'':r(k)).join(','));
 }
 const q=root.SFScientificHistory.parse(records.join('\n'),{...s,history_schema:'simsforge.mc-state-history.v1',move_trace:'history.csv.gz'});
 q.summary=s;return q;
}
function compatible(a,b){
 const fields=['kind','host_atoms','initial_catalog_sites','site_catalog_sha256','interstitial_type','attempts','initial_interstitials','gc_sampling','gc_move_fraction','swap_move_fraction','reference_type','exclusion_A'];
 return fields.every(k=>(a[k]??null)===(b[k]??null))&&near(a.temperature_K,b.temperature_K)&&near(a.mu_eV,b.mu_eV)&&['active_types','swap_types','delta_mu_eV','type_populations_initial','element_by_type'].every(k=>JSON.stringify(a[k]??null)===JSON.stringify(b[k]??null))&&(a.reservoir_reference?.reference_id??null)===(b.reservoir_reference?.reference_id??null);
}
async function read(set,c){
 const {index,folders,stage}=set,study=c.study??await json(index.get(c.base+'research-study.json')),metadata=await json(index.get(c.base+'metadata.json')),entries=new Map();
 const expected=study?.replicas??Array.from({length:c.replicaCount??(Number.isInteger(metadata?.replicas)?metadata.replicas:0)},(_,i)=>({id:'R'+String(i+1).padStart(2,'0')}));
 for(const r of expected)entries.set(r.id,{id:r.id,dir:c.base+'replicas/'+r.id+'/mc_'+stage+'/',expected:r});
 for(const e of c.entries??[]){const prev=entries.get(e.id);entries.set(e.id,{...prev,...e,unexpected:expected.length>0&&!prev});}
 if(!entries.size)entries.set('R01',{id:'R01',dir:c.base+'mc_'+stage+'/'});
 const rows=[];
 for(const e of entries.values()){
  const row={...e,source:folders.get(e.dir)??new Map(),status:'Missing',eligible:false,note:'No completed stage imported.'};rows.push(row);
  try{
   const statuses=[await json(index.get(c.base+'replica-'+e.id+'-status.json')),await json(index.get(c.base+'replicas/'+e.id+'/execution.json')),(await json(index.get(c.base+'replica-status.json')))?.replicas?.find(v=>v.id===e.id)].filter(Boolean),st=statuses[0];
   check(!e.unexpected,'Replica is not in the manifest.');
   check(statuses.every(v=>v.id===e.id&&v.status===st.status&&(!study||!v.exportId||v.exportId===study.exportId)),'Replica status or identity differs.');
   if(st&&st.status!=='complete'){row.status=st.status;row.note=st.error??'Replica not complete.';continue;}
   const s=await json(row.source.get('summary.json')),f=row.source.get('history.csv')??row.source.get('moves.csv');if(!s||!f)continue;
   check(known(s.kind)&&String(s.id)===stage&&(!c.temperature_K||near(c.temperature_K,s.temperature_K)),'Stage differs from condition metadata.');
   const plan=study?.protocol?.find(p=>String(p.id)===stage),seed=st?.stageSeeds?.[stage]??(study?.protocol?.find(p=>known(p.kind)||['canonical_swap','sgc_transmute','hybrid_c_sgc'].includes(p.kind))?.id===stage?e.expected?.seed:null);
   if(plan)check(s.kind===plan.kind&&s.attempts===plan.attempts,'Stage differs from planned protocol.');
   if(seed!=null)check(seed===s.seed,'Stage seed mismatch.');
   if(st)check(statuses.every(v=>v.returnCode===0),'Replica did not complete successfully.');
   if(st?.mu_eV!=null)check(near(st.mu_eV,s.mu_eV),'Reservoir potential differs from status.');
   if(st?.reference_id!=null)check(st.reference_id===s.reservoir_reference?.reference_id,'Reservoir reference differs from status.');
   if(c.concentration!=null){const ref=s.reservoir_reference;check(ref&&near(ref.concentration,c.concentration)&&ref.unit===c.unit,'Bulk reference target differs from condition.');}
   check(f.size<=512*1024*1024,'History exceeds 512 MiB.');
   row.result=parse(await f.text(),s);row.eligible=row.result.verified;row.status=row.eligible?'Verified':'Partial';row.note=row.eligible?'Completed history agrees with summary.':'Incomplete history; excluded from replica statistics.';
  }catch(err){row.status='Invalid';row.note=err.message;}
 }
 const eligible=rows.filter(r=>r.eligible),seeds=new Map();
 for(const r of eligible)seeds.set(r.result.summary.seed,(seeds.get(r.result.summary.seed)??0)+1);
 for(const r of eligible){if(!compatible(r.result.summary,eligible[0].result.summary)){r.eligible=false;r.status='Incompatible';r.note='Reservoir, geometry, or starting populations differ.';}else if(seeds.get(r.result.summary.seed)>1){r.eligible=false;r.status='Duplicate seed';r.note='Not an independent replica.';}}
 // Do not pool any cohort with conflicting thermodynamic identities.
 if(eligible.some(r=>r.status==='Incompatible'))for(const r of eligible){r.eligible=false;r.status='Incompatible';r.note='Incompatible replica cohort; pooling disabled.';}
 const valid=rows.filter(r=>r.eligible),s=valid[0]?.result.summary??rows.find(r=>r.result)?.result.summary,
 system={...study?.system,geometry:study?.system?.geometry??metadata?.configuration?.geometry,typeMap:{...Object.fromEntries((metadata?.design?.potential?.manual?.atom_type_mapping??[]).map((v,i)=>[i+1,v])),...study?.system?.typeMap,...s?.element_by_type}};
 return {c,rows,valid,s,system,metadata,study,stage,base:c.base,index};
}
function occupancy(q,x){const a=q.occupancy;let l=0,h=a.length-1;while(l<h){const m=Math.ceil((l+h)/2);if(a[m].x<=x)l=m;else h=m-1;}return a[l].y;}
function diagnostics(q){
 const w=Math.floor(q.n/5);if(w<100)return {pass:false,reason:'Fewer than 100 attempts per diagnostic block'};
 const block=fn=>[2,3,4].map(k=>{let sum=0,end=k===4?q.n:(k+1)*w;for(let x=k*w+1;x<=end;x++)sum+=fn(x);return sum/(end-k*w);}),range=a=>Math.max(...a)-Math.min(...a);
 const energy=range(block(x=>q.potential[x]/q.summary.host_atoms)),occ=range(block(x=>100*occupancy(q,x)/q.summary.initial_catalog_sites));
 const comp=Math.max(0,...(q.summary.active_types??[]).map(t=>range(block(x=>q.compAt(t,x))))),a=[q.acceptance('gcmc',4*w,w),q.acceptance('gcmc',q.n,q.n-4*w)];
 return {energy,occ,comp,acceptanceChange:Math.abs(a[1]-a[0]),pass:energy<=.001&&occ<=1&&comp<=1&&a.every(v=>v>0)&&Math.abs(a[1]-a[0])<=2};
}
root.SFGCResults={discover,read,parse,known,label,occupancy,diagnostics};if(typeof module!=='undefined')module.exports=root.SFGCResults;
})(globalThis);
