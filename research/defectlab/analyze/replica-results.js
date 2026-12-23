/* Canonical MC stage analysis. All files remain in the browser. */
(function(root){
'use strict';
const path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const MAX_ROWS=250000, MAX_BYTES=64*1024*1024;
const finite=x=>typeof x==='number'&&Number.isFinite(x);
const near=(a,b)=>Math.abs(a-b)<=Math.max(1e-7,Math.abs(a)*1e-11,Math.abs(b)*1e-11);
const require=(c,m)=>{if(!c)throw Error(m);};
const integer=(n,min=0)=>Number.isSafeInteger(n)&&n>=min;
const num=s=>s!==''&&s!=null&&Number.isFinite(Number(s))?Number(s):NaN;
const validPop=p=>p&&typeof p==='object'&&!Array.isArray(p)&&Object.keys(p).length>0&&Object.entries(p).every(([k,v])=>/^[1-9]\d*$/.test(k)&&integer(v));
const ordered=p=>Object.entries(p||{}).sort((a,b)=>Number(a[0])-Number(b[0]));
const samePop=(a,b)=>JSON.stringify(ordered(a))===JSON.stringify(ordered(b));
async function json(file){
 if(!file)return null;
 require(file.size<=2*1024*1024,'Metadata exceeds 2 MiB.');
 try{const o=JSON.parse(await file.text());require(o&&typeof o==='object'&&!Array.isArray(o),'Not an object');return o;}
 catch{throw Error('Invalid metadata: '+file.name);}
}
function parse(text,s){
 if(s?.history_schema){require(s.kind==='canonical_swap','Not a canonical stage.');return root.SFScientificHistory.parse(text,s);}
 const rows=text.trim().split(/\r?\n/);
 require(rows.length>=2&&rows.length<=MAX_ROWS+1,'Canonical CSV must contain 1–250,000 attempts.');
 const head=rows.shift().replace(/^\uFEFF/,'').split(',').map(x=>x.trim());
 const cols=['attempt','atom_id_1','atom_id_2','decision','state_E_eV'];
 require(new Set(head).size===head.length&&cols.every(k=>head.includes(k))&&!head.includes('move_family')&&!head.includes('N_after')&&!head.includes('old_type'),'Not a native canonical MC move log.');
 const ix=Object.fromEntries(head.map((k,i)=>[k,i]));
 const siteAware=head.includes('site_move_family'),families={substitutional:{attempts:0,accepted:0,rejected:0,unavailable:0},interstitial:{attempts:0,accepted:0,rejected:0,unavailable:0}};
 const n=rows.length,energy=new Float64Array(n+1),accepted=new Uint32Array(n+1);
 energy[0]=finite(s?.initial_energy_eV)?s.initial_energy_eV:NaN;
 for(let i=1;i<=n;i++){
  const v=rows[i-1].split(',');
  require(v.length===head.length&&num(v[ix.attempt])===i,'Missing or out-of-order MC attempt '+i+'.');
  const u=num(v[ix.state_E_eV]),d=v[ix.decision].trim(),a=num(v[ix.atom_id_1]),b=num(v[ix.atom_id_2]);
  if(siteAware){
   const f=v[ix.site_move_family];require(Object.hasOwn(families,f)&&['accepted','rejected','unavailable'].includes(d)&&integer(a,1)&&(f==='interstitial'?(v[ix.atom_id_2]===''||integer(b,1)&&(a!==b||d==='unavailable')):integer(b,1)&&a!==b&&d!=='unavailable'),'Invalid site-aware canonical attempt '+i+'.');
   families[f].attempts++;families[f][d]++;
  }else require(integer(a,1)&&integer(b,1)&&a!==b&&(d==='accepted'||d==='rejected'),'Invalid canonical attempt '+i+'.');
  require(finite(u),'Invalid energy at attempt '+i+'.');
  if(finite(energy[i-1])){
   if(d!=='accepted')require(near(u,energy[i-1]),'Rejected move changed the accepted energy at attempt '+i+'.');
   else if(ix.delta_E_eV!=null)require(finite(num(v[ix.delta_E_eV]))&&near(u-energy[i-1],num(v[ix.delta_E_eV])),'Accepted move energy difference disagrees at attempt '+i+'.');
  }
  energy[i]=u;accepted[i]=accepted[i-1]+(d==='accepted'?1:0);
 }
 let verified=false;
 if(s){
  require(s.schema==='simsforge.mc-stage-summary.v1'&&s.kind==='canonical_swap','Summary does not describe native canonical MC.');
  require(integer(s.attempts,1)&&s.attempts>=n&&integer(s.atom_count,1)&&finite(s.initial_energy_eV)&&finite(s.final_energy_eV)&&finite(s.temperature_K)&&s.temperature_K>0&&integer(s.seed,0),'Invalid canonical stage summary.');
  require(validPop(s.type_populations_initial)&&validPop(s.type_populations_final)&&samePop(s.type_populations_initial,s.type_populations_final)&&Object.values(s.type_populations_initial).reduce((a,b)=>a+b,0)===s.atom_count,'Canonical populations are not conserved.');
  require(!!s.site_canonical===siteAware,'Site-aware summary and log disagree.');
  require(Array.isArray(s.swap_types)&&s.swap_types.length>=(siteAware?1:2)&& (siteAware||s.swap_types.length===2)&&new Set(s.swap_types).size===s.swap_types.length&&s.swap_types.every(t=>integer(t,1)&&(siteAware||s.type_populations_initial[t]>0)),'Invalid canonical swap species.');
  if(siteAware&&s.attempts===n)for(const [f,v] of Object.entries(families))for(const [k,count] of Object.entries(v))require(s.move_families?.[f]?.[k]===count,'Move family accounting differs from summary.');
  if(s.attempts===n){
   require(near(energy[n],s.final_energy_eV)&&s.accepted_swaps===accepted[n]&&s.rejected_swaps===n-accepted[n],'Final energy or acceptance counts disagree with the stage summary.');
   verified=true;
  }
 }
 return {n,energy,accepted,summary:s,verified,moveFamilies:siteAware?families:null};
}
function stats(values){
 const a=values.filter(Number.isFinite),n=a.length;
 if(!n)return {n:0,mean:null,sd:null};
 // Center the variance about the mean, not the raw sum of squares.
 const mean=a.reduce((m,x,i)=>m+(x-m)/(i+1),0);
 return {n,mean,sd:n>1?Math.sqrt(a.reduce((m,x)=>m+(x-mean)**2,0)/(n-1)):null};
}
function sampleAt(r,x,metric,window=100,mode='atom'){
 if(x>r.n||x<0)return NaN;
 if(metric==='acceptance'){
  if(x===0)return NaN;
  const start=Math.max(0,x-window);return 100*(r.accepted[x]-r.accepted[start])/(x-start);
 }
 if(!finite(r.energy[x]))return NaN;
 if(mode==='relative')return finite(r.energy[0])?r.energy[x]-r.energy[0]:NaN;
 return mode==='atom'?(r.summary?.atom_count?r.energy[x]/r.summary.atom_count:NaN):r.energy[x];
}
function compatible(a,b){
 return !!a.site_canonical===!!b.site_canonical&&(!a.site_canonical||JSON.stringify(a.site_permissions)===JSON.stringify(b.site_permissions)&&a.interstitial_move_fraction===b.interstitial_move_fraction)&&a.atom_count===b.atom_count&&near(a.temperature_K,b.temperature_K)&&a.attempts===b.attempts&&samePop(a.type_populations_initial,b.type_populations_initial)&&JSON.stringify([...a.swap_types].sort())===JSON.stringify([...b.swap_types].sort());
}
function systemInfo(study,meta){
 const c=meta?.configuration||{},d=meta?.design||{};
 return {typeMap:study?.system?.typeMap??Object.fromEntries((d.potential?.manual?.atom_type_mapping||[]).map((e,i)=>[i+1,e])),
  atomCount:study?.system?.atomCount??d.structure?.atom_count??null,
  boundary:study?.system?.boundary??d.structure?.boundary??null,
  parent:study?.system?.parent??c.parent??null,geometry:study?.system?.geometry??c.geometry??null,
  latticeParameterA:study?.system?.latticeParameterA??c.lattice_parameter??null};
}
const idPattern=/^R\d{2,}$/;
async function discover(files,legacy){
 const indexed=new Map(), dirs=new Map(), metaCache=new Map();
 for(const f of files){
  const p=path(f);
  if(!p||p.includes('\\')||p.split('/').some(k=>!k||k==='.'||k==='..'))continue;
  indexed.set(p,f);
  const i=p.lastIndexOf('/'),dir=p.slice(0,i+1),name=p.slice(i+1);
  if(!dirs.has(dir))dirs.set(dir,new Map());
  dirs.get(dir).set(name,f);
 }
 const groups=new Map(),claimed=new Set();
 async function context(base){
  if(!metaCache.has(base)){
   let study=null,meta=null,status=null,error=null;
   try{
    study=await json(indexed.get(base+'research-study.json'));
    if(study&&study.schema!=='simsforge.research-study.v1')throw Error('Unsupported study manifest.');
    meta=await json(indexed.get(base+'metadata.json'));
    if(meta&&meta.schema!=='simsforge.results.v1')meta=null;
    status=await json(indexed.get(base+'replica-status.json'));
    if(status&&(!study||status.schema!=='simsforge.replica-status.v1'||status.exportId!==study.exportId||!Array.isArray(status.replicas)))throw Error('Replica status does not match study metadata.');
   }catch(e){error=e.message;status=null;}
   if(study&&(!Array.isArray(study.replicas)||study.replicas.length>20||!Array.isArray(study.protocol)||!study.replicas.every(r=>idPattern.test(r?.id))||new Set(study.replicas.map(r=>r.id)).size!==study.replicas.length)){error='Invalid study replica list.';study=null;}
   metaCache.set(base,{study,meta,status,error,system:systemInfo(study,meta)});
  }
  return metaCache.get(base);
 }
 function group(base,stage,ctx,replicated){
  const key=base+'::'+stage;
  if(!groups.has(key))groups.set(key,{kind:'canonical-dashboard',base,stage,ctx,replicated,entries:new Map(),title:(base.replace(/\/$/,'')||'Selected files')+' · Canonical MC'+(stage?' '+stage:'')});
  return groups.get(key);
 }
 for(const d of legacy){
  if(d.kind!=='mc')continue;
  const dir=d.folder==='Selected files'?'':d.folder+'/';
  const source=dirs.get(dir)||d.g;
  let s=null;try{s=await json(source.get('summary.json'));}catch{}
  // Existing noncanonical parsers keep their own strict validation path.
  if(s?.kind!=='canonical_swap'){
   if(s)continue;
   const header=await source.get('moves.csv')?.slice(0,1024).text();
   if(!header?.split(/\r?\n/)[0].split(',').includes('atom_id_1'))continue;
  }
  const m=dir.match(/^(.*?)(?:replicas\/(R\d{2,})\/)?mc_(\d+)\/$/);
  const base=m?m[1]:dir,stage=m?m[3]:(s?.id||''),id=m?.[2]||'Run';
  const ctx=await context(base),g=group(base,stage,ctx,!!m?.[2]);
  g.entries.set(id,{id,source,summary:s,dir});claimed.add(d);
 }
 // Include scheduled canonical stages and missing replicas even when there is no trace.
 for(const [dir,g] of dirs){
  if(!g.has('research-study.json')||/(^|\/)configuration\/$/.test(dir))continue;
  const ctx=await context(dir);
  if(ctx.study?.execution!=='seeded_replicas'||!ctx.study.replicas.length)continue;
  for(const p of ctx.study.protocol.filter(p=>p.kind==='canonical_swap'&&/^\d{3,}$/.test(p.id))){
   if(ctx.study.replicas.length>1||[...dirs.keys()].some(k=>k.startsWith(dir+'replicas/')))group(dir,p.id,ctx,true);
  }
 }
 for(const g of groups.values()){
  if(g.replicated&&g.ctx.study)for(const r of g.ctx.study.replicas){
   if(!g.entries.has(r.id)){
    const dir=g.base+'replicas/'+r.id+'/mc_'+g.stage+'/';
    g.entries.set(r.id,{id:r.id,source:dirs.get(dir)||new Map(),summary:null,dir});
   }
  }
  g.indexed=indexed;
 }
 return [...groups.values(),...legacy.filter(d=>!claimed.has(d))];
}
async function read(g){
 const rows=[], {ctx}=g, plan=ctx.study?.protocol?.find(p=>p.id===g.stage);
 for(const entry of [...g.entries.values()].sort((a,b)=>a.id.localeCompare(b.id,undefined,{numeric:true}))){
  const {id,source,dir}=entry, r={...entry,result:null,eligible:false,status:'Missing',note:'No move log imported.'};
  rows.push(r);
  try{
   let status=null,execution=null;
   if(g.replicated){
    const expected=ctx.study?.replicas?.find(x=>x.id===id);
    const separate=await json(g.indexed.get(g.base+'replica-'+id+'-status.json'));
    const sequential=ctx.status?.replicas?.find(x=>x.id===id);
    execution=await json(g.indexed.get(g.base+'replicas/'+id+'/execution.json'));
    status=separate??sequential??execution;
    for(const v of [separate,sequential,execution].filter(Boolean)){
     require(v.id===id&&(!expected||v.seed===expected.seed)&&(!v.directory||v.directory==='replicas/'+id)&&['pending','running','complete','failed'].includes(v.status),'Replica identity or status mismatch.');
     if(v.exportId!=null&&ctx.study)require(v.exportId===ctx.study.exportId,'Replica belongs to a different export.');
     require(v.status!=='complete'||v.returnCode===0,'Successful status has a missing or nonzero return code.');
    }
    if(status&&execution)require(status.status===execution.status,'Replica execution and scheduler status disagree.');
    if(separate&&sequential)require(separate.status===sequential.status,'Replica status records disagree.');
    if(status?.stageSeeds?.[g.stage]!=null&&execution?.stageSeeds?.[g.stage]!=null)require(status.stageSeeds[g.stage]===execution.stageSeeds[g.stage],'Replica stage seed records disagree.');
    if(ctx.study)require(expected,'Replica is not listed in study metadata.');
   }
   const f=source.get('history.csv')||source.get('moves.csv'),summary=entry.summary??await json(source.get('summary.json'));
   if(!f){r.status=status?.status==='failed'?'Failed':status?.status==='running'?'Running':status?.status==='pending'?'Pending':'Missing';r.note=status?.error||'No move log imported.';continue;}
   require(f.size<=(summary?.history_schema?128*1024*1024:MAX_BYTES),'State history exceeds the browser per-file limit.');
   r.result=parse(await f.text(),summary);
   // Scientific final MC stages share the single job-level final structure.
   // Only accept the parent file when the completed run manifest links it
   // to this exact stage (or the individual files were explicitly selected).
   if(summary?.final_structure_only&&r.result.verified){
    const base=dir.replace(/mc_\d+\/$/,'');
    const manifest=await json(g.indexed.get(base+'mc_run.json'));
    if(manifest?.schema==='simsforge.mc-run.v1'&&manifest.status==='complete'&&manifest.mc_steps?.some(v=>v.id===summary.id&&v.stage_end_structure==='results/final.data'&&v.attempts===summary.attempts))r.finalStructure=g.indexed.get(base+'final.data');
    else if(!dir)r.finalStructure=source.get('final.data');
   }
   r.status=r.result.verified?'Stage verified':'Partial';
   r.note=r.result.verified?(summary?.history_schema?'Scientific state history and summary agree; full trial proposals were not retained.':'Stage summary and full move log agree.'):'Incomplete or missing stage summary; excluded from statistics.';
   if(status&&status.status!=='complete'){
    r.status=status.status==='failed'?'Failed':status.status==='running'?'Running':'Pending';
    r.note='Replica job is not complete; excluded from statistics.';continue;
   }
   if(summary){
    if(g.stage)require(String(summary.id)===String(g.stage),'Stage ID differs from directory.');
    if(plan)require(plan.kind==='canonical_swap'&&plan.attempts===summary.attempts&&(!finite(plan.temperatureK)||near(plan.temperatureK,summary.temperature_K)),'Stage differs from planned protocol.');
    if(ctx.system.atomCount!=null)require(ctx.system.atomCount===summary.atom_count,'Atom count differs from study metadata.');
    const plannedSeed=status?.stageSeeds?.[g.stage]??execution?.stageSeeds?.[g.stage]??(ctx.study?.protocol?.find(p=>p.kind.includes('canonical')||p.kind.includes('gcmc')||p.kind.includes('sgc')||p.kind.startsWith('hybrid'))?.id===g.stage?ctx.study?.replicas?.find(q=>q.id===id)?.seed:null);
    if(plannedSeed!=null)require(summary.seed===plannedSeed,'Stage seed differs from planned replica seed.');
   }
   if(ctx.error)throw Error(ctx.error);
   r.eligible=r.result.verified;
   if(status?.status==='complete'&&r.eligible)r.status='Complete';
  }catch(e){r.eligible=false;r.status='Invalid';r.note=e.message;}
 }
 const eligible=rows.filter(r=>r.eligible);
 if(eligible.length>1){
  const reference=eligible[0].result.summary;
  if(eligible.some(r=>!compatible(reference,r.result.summary)))for(const r of eligible){r.eligible=false;r.note='Replica conditions differ; no pooled statistics.';r.status='Incompatible';}
  else{
   const counts=new Map();for(const r of eligible){const seed=r.result.summary.seed;counts.set(seed,(counts.get(seed)||0)+1);}
   for(const r of eligible)if(counts.get(r.result.summary.seed)>1){r.eligible=false;r.status='Duplicate seed';r.note='Identical stage seed; not treated as independent.';}
  }
 }
 return {g,rows,system:ctx.system};
}
function structureFiles(row){
 const items=[];
 const final=row.result?.verified?row.result.n:null;
 for(const [name,file] of row.source){
  const m=name.match(/^snapshot_(\d+)\.dump$/);
  if(m&&integer(Number(m[1]),1)&&Number(m[1])<=(row.result?.n??0))items.push({attempt:Number(m[1]),file,final:Number(m[1])===final});
 }
 if(final!==null&&(row.finalStructure||row.source.has('end.data'))){
  const i=items.findIndex(f=>f.attempt===final);
  if(i<0)items.push({attempt:final,file:row.finalStructure||row.source.get('end.data'),final:true});
 }
 return items.sort((a,b)=>a.attempt-b.attempt);
}
const api={discover,read,parse,stats,sampleAt,structureFiles,compatible,samePop};
root.SFReplicaResults=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
