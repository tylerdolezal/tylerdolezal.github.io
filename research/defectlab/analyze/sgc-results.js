/* SGC fixed-chemical-potential and adaptive calibration results. No simulation code. */
(function(root){
'use strict';
const R=root.SFReplicaResults,C=root.SFCustomResults,I=root.SFSGCStudy??(typeof module!=='undefined'?require('../src/sgc-study.js'):null);
const known=k=>['sgc_transmute','hybrid_c_sgc'].includes(k);
const path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const dir=p=>p.slice(0,p.lastIndexOf('/')+1);
const fname=p=>p.slice(p.lastIndexOf('/')+1);
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
const finite=Number.isFinite,integer=(n,min=0)=>Number.isSafeInteger(n)&&n>=min;
const near=(a,b)=>finite(a)&&finite(b)&&Math.abs(a-b)<=Math.max(1e-7,1e-11*Math.abs(a),1e-11*Math.abs(b));
const sum=a=>a.reduce((s,v)=>s+v,0);
const same=(a,b)=>a&&b&&Object.keys(a).length===Object.keys(b).length&&Object.keys(a).every(k=>near(a[k],b[k]));
const validPop=p=>p&&Object.keys(p).length&&Object.entries(p).every(([t,v])=>/^[1-9]\d*$/.test(t)&&integer(v));
const num=x=>x!==''&&x!=null&&finite(Number(x))?Number(x):NaN;
const stats=R.stats;
const label=(system,t)=>system?.typeMap?.[t]||'Type '+t;
async function json(f){if(!f)return null;check(f.size<=8*1024*1024,'Metadata exceeds 8 MiB: '+f.name);return JSON.parse(await f.text());}
function csv(text,required){
 const rows=text.trim().split(/\r?\n/),headers=rows.shift().replace(/^\uFEFF/,'').split(',').map(s=>s.trim());
 check(rows.length>=1&&rows.length<=2000000,'CSV must contain 1–2,000,000 rows.');
 check(new Set(headers).size===headers.length&&required.every(k=>headers.includes(k)),'Missing or duplicated CSV columns.');
 const ix=Object.fromEntries(headers.map((h,i)=>[h,i]));
 return {rows,read:(line,i)=>{const a=line.split(',');check(a.length===headers.length,'Malformed CSV row '+(i+2));return k=>a[ix[k]]?.trim();}};
}
function parse(text,s){
 if(s?.history_schema){check(known(s.kind),'Not an SGC stage.');return root.SFScientificHistory.parse(text,s);}
 check(s?.schema==='simsforge.mc-stage-summary.v1'&&known(s.kind),'Missing or incompatible SGC stage summary.');
 const active=s.active_types,mu=s.delta_mu_eV,N=s.atom_count,A=s.active_atom_count,hybrid=s.kind==='hybrid_c_sgc';
 check(integer(s.attempts,1)&&integer(N,1)&&integer(A,1)&&A<=N&&integer(s.seed)&&finite(s.temperature_K)&&s.temperature_K>0&&finite(s.initial_energy_eV)&&finite(s.final_energy_eV),'Invalid SGC stage identity or energies.');
 check(Array.isArray(active)&&active.length>=2&&active.length<=256&&new Set(active).size===active.length&&active.every(t=>integer(t,1))&&active.includes(s.reference_type)&&mu&&Object.keys(mu).length===active.length&&active.every(t=>finite(mu[t]))&&mu[s.reference_type]===0,'Invalid active species or relative chemical potentials.');
 check(validPop(s.type_populations_initial)&&validPop(s.type_populations_final)&&sum(Object.values(s.type_populations_initial))===N&&sum(active.map(t=>s.type_populations_initial[t]))===A&&s.spectator_atom_count===N-A,'Invalid initial and final populations.');
 if(hybrid)check(s.swap_types?.length===2&&s.swap_types[0]!==s.swap_types[1]&&s.swap_types.every(t=>active.includes(t))&&s.swap_move_fraction>0&&s.swap_move_fraction<1,'Invalid canonical swap configuration.');
 const cs=csv(text,['attempt','decision','old_type','proposed_type','state_type','atom_id','state_E_eV','delta_E_eV','old_type_count_after','proposed_type_count_after',...(hybrid?['move_family','proposal','chemical_work_eV','N_before','N_after','second_atom_id']:['delta_mu_new_minus_old_eV'])]);
 const n=cs.rows.length;
 check(n<=s.attempts,'Move log exceeds planned attempts.');
 const energy=new Float64Array(n+1),potential=new Float64Array(n+1),pop={...s.type_populations_initial};
 const changes=Object.fromEntries(Object.entries(pop).map(([t,v])=>[t,[[0,v]]]));
 const families=Object.fromEntries(['sgc',...(hybrid?['canonical']:[])].map(k=>[k,{attempts:new Uint32Array(n+1),accepted:new Uint32Array(n+1),unavailable:new Uint32Array(n+1)}]));
 energy[0]=s.initial_energy_eV;let work=sum(active.map(t=>mu[t]*pop[t]));potential[0]=energy[0]-work;
 for(let x=1;x<=n;x++){
  const r=cs.read(cs.rows[x-1],x-1),family=hybrid?r('move_family'):'sgc',d=r('decision'),old=num(r('old_type')),next=num(r('proposed_type')),u=num(r('state_E_eV')),delta=num(r('delta_E_eV'));
  const fail=m=>check(false,'Attempt '+x+': '+m);
  if(num(r('attempt'))!==x||!families[family]||!active.includes(old)||!active.includes(next)||old===next||!finite(u)||!finite(delta))fail('invalid move identity or energy.');
  if(!['accepted','rejected','unavailable'].includes(d))fail('invalid decision.');
  if(hybrid&&(num(r('N_before'))!==0||num(r('N_after'))!==0||r('proposal')!==(family==='sgc'?'transmute':'swap')))fail('unexpected move family or occupancy.');
  const chemical=family==='sgc'?mu[next]-mu[old]:0;
  if(!near(num(r(hybrid?'chemical_work_eV':'delta_mu_new_minus_old_eV')),chemical))fail('chemical work differs from Δμ.');
  if(family==='sgc'){
   if(d==='unavailable'||!integer(num(r('atom_id')),1)||pop[old]<1)fail('invalid transmutation.');
   if(d==='accepted'){pop[old]--;pop[next]++;changes[old].push([x,pop[old]]);changes[next].push([x,pop[next]]);work+=chemical;}
  }else{
   if(old!==s.swap_types[0]||next!==s.swap_types[1])fail('unexpected swap types.');
   if(d==='unavailable'){if(pop[old]>0&&pop[next]>0||delta!==0)fail('unavailable swap with populated species.');}
   else if(!pop[old]||!pop[next]||!integer(num(r('atom_id')),1)||!integer(num(r('second_atom_id')),1)||r('atom_id')===r('second_atom_id'))fail('invalid swap atoms.');
  }
  if(d!=='unavailable'&&num(r('state_type'))!==(d==='accepted'?next:old))fail('accepted state type disagrees.');
  if(num(r('old_type_count_after'))!==pop[old]||num(r('proposed_type_count_after'))!==pop[next])fail('population accounting disagrees.');
  if(!near(u-energy[x-1],d==='accepted'?delta:0))fail('accepted-state energy disagrees.');
  energy[x]=u;potential[x]=u-work;
  for(const [k,f] of Object.entries(families)){f.attempts[x]=f.attempts[x-1]+(k===family?1:0);f.accepted[x]=f.accepted[x-1]+(k===family&&d==='accepted'?1:0);f.unavailable[x]=f.unavailable[x-1]+(k===family&&d==='unavailable'?1:0);}
 }
 const sg=families.sgc,ca=families.canonical,complete=n===s.attempts;
 if(complete){
  check(same(pop,s.type_populations_final)&&near(energy[n],s.final_energy_eV),'Final populations or energy disagree with summary.');
  check(s.accepted_transmutations===sg.accepted[n]&&s.rejected_transmutations===sg.attempts[n]-sg.accepted[n],'Transmutation counts disagree with summary.');
  if(hybrid)check(s.sgc_attempts===sg.attempts[n]&&s.gcmc_attempts===0&&s.canonical_attempts===ca.attempts[n]&&s.accepted_swaps===ca.accepted[n]&&s.unavailable_swaps===ca.unavailable[n]&&s.rejected_swaps===ca.attempts[n]-ca.accepted[n]-ca.unavailable[n],'Canonical move counts disagree with summary.');
 }
 const countAt=(t,x)=>{const a=changes[t];if(!a||x<0||x>n)return NaN;let l=0,h=a.length-1;while(l<h){const m=Math.ceil((l+h)/2);if(a[m][0]<=x)l=m;else h=m-1;}return a[l][1];};
 const populationAt=x=>Object.fromEntries(Object.keys(changes).map(t=>[t,countAt(t,x)]));
 const compAt=(t,x)=>100*countAt(t,x)/A;
 const acceptance=(family,x,w)=>{const f=families[family],k=Math.max(0,x-w),a=f.attempts[x]-f.attempts[k];return a?100*(f.accepted[x]-f.accepted[k])/a:NaN;};
 const average=(fn,start,end)=>{let v=0;for(let x=start;x<=end;x++)v+=fn(x);return v/(end-start+1);};
 const late=(fn)=>average(fn,Math.floor(n/2)+1,n);
 const diagnostics=()=>{
  const w=Math.floor(n/5);if(w<100)return {pass:false,reason:'Fewer than 100 attempts per diagnostic block'};
  const block=fn=>[2,3,4].map(k=>average(fn,k*w+1,k===4?n:(k+1)*w)),range=a=>Math.max(...a)-Math.min(...a);
  const y=range(block(x=>potential[x]/N)),c=Math.max(...active.map(t=>range(block(x=>compAt(t,x)))));
  const a=[3,4].map(k=>acceptance('sgc',k===4?n:(k+1)*w,k===4?n-k*w:w));
  return {potentialRange:y,compositionRange:c,acceptanceChange:Math.abs(a[1]-a[0]),pass:y<=.001&&c<=1&&a.every(v=>v>0)&&Math.abs(a[1]-a[0])<=2};
 };
 return {summary:s,n,verified:complete,energy,potential,families,countAt,compAt,populationAt,acceptance,late,diagnostics};
}
const escaped=s=>s.replace(/[.*+?^$${}()|[\]\\]/g,'\\$&');
async function discover(files){
 const index=new Map(),folders=new Map(),claimed=new Set(),sets=[];
 for(const f of files){const p=path(f);if(!p||p.includes('\\')||p.split('/').some(k=>!k||k==='.'||k==='..'))continue;index.set(p,f);const d=dir(p);if(!folders.has(d))folders.set(d,new Map());folders.get(d).set(fname(p),f);}
 const add=(base,mode,conditions,manifest=null,stage=null,title=null)=>{const set={kind:'sgc-dashboard',base,mode,conditions,manifest,stage,index,folders,title:title||((base.replace(/\/$/,'')||'Selected files')+' · '+(mode==='known'?'SGC-MC':'SGC calibration'))};sets.push(set);return set;};
 for(const [p,f] of index)if(fname(p)==='sgc-study.json'&&!/(^|\/)configuration\//.test(p)){
  const m=await json(f);check(m.schema==='simsforge.sgc-study.v1'&&['known','calibrate'].includes(m.mode)&&Array.isArray(m.conditions)&&m.conditions.length>=1&&m.conditions.length<=100&&integer(m.replicas,1)&&m.replicas<=20&&m.conditions.every((c,i)=>c.id==='C'+String(i+1).padStart(3,'0')),'Invalid SGC condition matrix.');
  const base=dir(p),conditions=m.conditions.map(c=>({...c,base:base+'conditions/'+c.id+'/',study:c.researchStudy??null,replicaCount:m.replicas}));
  add(base,m.mode,conditions,m,m.stageId);for(const k of index.keys())if(k===p||k.startsWith(base+'conditions/'))claimed.add(k);
 }
 for(const [p,f] of index)if(fname(p)==='condition.json'&&!claimed.has(p)){
  const c=await json(f);if(c?.schema!=='simsforge.sgc-condition.v1'||!['known','calibrate'].includes(c.mode))continue;
  const base=dir(p),study=await json(index.get(base+'research-study.json')),stage=study?.protocol?.find(s=>known(s.kind))?.id;
  add(base,c.mode,[{...c,base,study}],null,stage);for(const k of index.keys())if(k.startsWith(base))claimed.add(k);
 }
 for(const [p,f] of index)if(fname(p)==='research-study.json'&&!claimed.has(p)&&!/(^|\/)configuration\//.test(p)){
  const study=await json(f),base=dir(p);
  if(study?.schema!=='simsforge.research-study.v1'||!Array.isArray(study.protocol))continue;
  for(const stage of study.protocol.filter(s=>known(s.kind))){
   add(base,'known',[{id:'C001',base,study,temperature_K:stage.temperatureK,delta_mu_eV:stage.deltaMuEV}],null,stage.id);
   const re=new RegExp('^(?:replicas/R[0-9]+/)?mc_'+escaped(stage.id)+'/');
   for(const k of index.keys())if(k.startsWith(base)&&re.test(k.slice(base.length))&&['summary.json','moves.csv','history.csv'].includes(fname(k)))claimed.add(k);
  }
 }
 const loose=new Map();
 for(const [p,f] of index)if(!claimed.has(p)&&fname(p)==='summary.json'){
  let s;try{s=await json(f);}catch{continue;}if(!known(s?.kind))continue;
  const d=dir(p),m=d.match(/^(.*?)(?:replicas\/(R\d+)\/)?mc_(\d+)\/$/),base=m?m[1]:d,stage=m?m[3]:s.id,key=base+'::'+stage;
  if(!loose.has(key))loose.set(key,{base,stage,id:'C001',temperature_K:s.temperature_K,delta_mu_eV:s.delta_mu_eV,entries:[]});
  loose.get(key).entries.push({id:m?.[2]||'R01',dir:d});claimed.add(p);claimed.add(d+'moves.csv');claimed.add(d+'history.csv');
 }
 for(const c of loose.values())add(c.base,'known',[c],null,c.stage);
 for(const [p,f] of index)if(fname(p)==='calibration.json'&&!claimed.has(p)){
  const raw=await json(f);if(raw?.schema!=='simsforge.sgc-calibration.v1')continue;
  const base=dir(p);add(base,'calibrate',[{id:'C001',base,calDir:base,temperature_K:raw.temperature_K,target_fractions:raw.target_fractions}],null,null);claimed.add(p);
 }
 return {sets,remaining:files.filter(f=>!claimed.has(path(f)))};
}
function compatible(a,b,planned=false){return a.kind===b.kind&&near(a.temperature_K,b.temperature_K)&&a.atom_count===b.atom_count&&a.active_atom_count===b.active_atom_count&&a.attempts===b.attempts&&a.reference_type===b.reference_type&&same(a.delta_mu_eV,b.delta_mu_eV)&&(planned||same(a.type_populations_initial,b.type_populations_initial))&&JSON.stringify(a.swap_types??[])===JSON.stringify(b.swap_types??[])&&(!a.swap_types||near(a.swap_move_fraction,b.swap_move_fraction));}
function validatedProbe(value,request,summary,study){
 check(value?.schema==='simsforge.sgc-discovery-probe.v1'&&value.method==='dilute_energy_probe'&&value.index===request.index&&value.points===request.points&&near(value.temperature_K,summary.temperature_K)&&value.reference_type===summary.reference_type&&Array.isArray(value.active_types)&&same(Object.fromEntries(value.active_types.map(t=>[t,1])),Object.fromEntries(summary.active_types.map(t=>[t,1])))&&finite(value.lower_eV)&&finite(value.upper_eV)&&value.upper_eV>value.lower_eV,'Missing or inconsistent energy-probe provenance.');
 check(summary.active_types.length===2&&summary.active_atom_count===summary.atom_count&&request.reference_type===summary.reference_type,'Energy probe requires the requested binary active bulk pool.');
 const ref=summary.reference_type,t=summary.active_types.find(t=>t!==ref),expected=value.index===value.points-1?value.upper_eV:value.lower_eV+(value.upper_eV-value.lower_eV)*value.index/(value.points-1);
 check(same(value.delta_mu_eV,summary.delta_mu_eV)&&near(value.delta_mu_eV[t],expected)&&value.delta_mu_eV[ref]===0,'Energy-probe grid point differs from the executed Δμ.');
 const keys=Object.keys(study?.energy_model?.fingerprints??{}).sort();
 check(keys.length>0&&keys.length===Object.keys(value.fingerprints??{}).length&&keys.every(k=>value.fingerprints[k]===study.energy_model.fingerprints[k]),'Energy-probe input fingerprints differ from the study.');
 return value;
}
function validateInitialization(plan,report,s,id,relaxation){
 if(!plan){check(!report,'Unplanned composition initialization.');return;}
 const row=plan.replicas?.find(r=>r.id===id);
 check(plan.policy==='target_offset_v1'&&report?.policy===plan.policy&&row&&relaxation&&s.active_types.length===2&&s.active_atom_count===s.atom_count&&
  s.active_types.includes(plan.solute_type)&&plan.reference_type===s.reference_type&&plan.solute_type!==s.reference_type&&
  report.replica===id&&report.solute_type===plan.solute_type&&report.reference_type===plan.reference_type&&near(report.target_fraction,plan.target_fraction)&&near(report.offset_fraction,plan.offset_fraction)&&near(report.fraction,row.fraction)&&
  finite(row.fraction)&&row.fraction>=0&&row.fraction<=1&&report.atom_count===s.atom_count&&report.seed===(s.seed^0x53464743),'Invalid target-centered initialization provenance.');
 const count=Math.floor(row.fraction*s.atom_count+0.5);
 check(report.actual_solute_count===count&&s.type_populations_initial[plan.solute_type]===count&&s.type_populations_initial[s.reference_type]===s.atom_count-count,'Initial populations differ from the planned composition.');
}
function conditionDiagnostics(d){
 const rows=d.valid??[],diagnostics=rows.map(r=>({id:r.id,...r.result.diagnostics()}));
 if(d.initialization&&rows.length>1){
  const range=Math.max(...d.s.active_types.map(t=>{const a=rows.map(r=>r.result.late(x=>r.result.compAt(t,x)));return Math.max(...a)-Math.min(...a);}));
  for(const v of diagnostics){v.replicaCompositionRange=range;if(range>1){v.pass=false;v.reason='Late compositions differ by more than 1 pp across independent starts';}}
 }
 return diagnostics;
}
function studyIntent(set,c,study,metadata){
 const stage=metadata?.design?.protocol?.find(s=>String(s.id).padStart(3,'0')===String(set.stage).padStart(3,'0'))??metadata?.design?.protocol?.find(s=>known(s.kind));
 return I.intentFor({mode:set.mode,explicit:[c?.study_intent,set.manifest?.study_intent,study?.study_intent,metadata?.study_intent],discoveryMode:set.manifest?.discovery_mode,discovery:c?.discovery??study?.discovery,workflow:set.manifest?.workflow,stage,conditions:set.conditions??[]});
}
function conditionHealth(q,mode){
 const failed=q.healthFailed===true||['failed','invalid','sampling_failed','Invalid','Incompatible'].includes(q.status);
 const healthy=!failed&&(mode==='known'?q.status==='verified'&&q.expected>0&&q.diagnostics?.length===q.expected&&q.diagnostics.every(d=>d.pass):q.certified===true);
 const text=failed?'Execution or validation failure':healthy?(mode==='known'?'Late-window screen passed; equilibrium unproven':q.raw?.statistical_policy==='simsforge.sgc-correlated-sampling.v1'?'Calibration confirmed':'Legacy calibration confirmed under original criteria; correlation unresolved'):'Equilibration uncertain or incomplete';
 return {failed,healthy,text,color:failed?'#b84d48':healthy?'#478568':'#b58a38'};
}
async function readKnown(set,c){
 const {index,folders,stage}=set,study=c.study??await json(index.get(c.base+'research-study.json')),plan=study?.protocol?.find(s=>String(s.id)===String(stage)),system={...study?.system,typeMap:study?.system?.typeMap??{}};
 const metadata=await json(index.get(c.base+'metadata.json')),study_intent=studyIntent(set,c,study,metadata);
 const initialization=c.initialization??study?.initialization??null;
 if(c.initialization&&study?.initialization)check(JSON.stringify(c.initialization)===JSON.stringify(study.initialization),'Initialization manifests disagree.');
 const entries=new Map(),ids=study?.replicas??Array.from({length:c.replicaCount??0},(_,i)=>({id:'R'+String(i+1).padStart(2,'0')}));
 for(const r of ids)entries.set(r.id,{id:r.id,dir:c.base+'replicas/'+r.id+'/mc_'+stage+'/',expected:r});
 for(const e of c.entries??[])entries.set(e.id,e);
 for(const d of folders.keys())if(d.startsWith(c.base)){
  const m=d.slice(c.base.length).match(/^replicas\/(R\d+)\/mc_(\d+)\/$/);
  if(m&&m[2]===String(stage)&&!entries.has(m[1]))entries.set(m[1],{id:m[1],dir:d,unexpected:!!ids.length});
 }
 if(!entries.size)entries.set('R01',{id:'R01',dir:c.base+'mc_'+stage+'/'});
 const rows=[];
 for(const e of [...entries.values()].sort((a,b)=>a.id.localeCompare(b.id))){
  const r={...e,source:folders.get(e.dir)??new Map(),result:null,eligible:false,status:'Missing',note:'No completed stage imported.'};rows.push(r);
  try{
   const st=await json(index.get(c.base+'replica-'+e.id+'-status.json')),ex=await json(index.get(c.base+'replicas/'+e.id+'/execution.json')),sequential=(await json(index.get(c.base+'replica-status.json')))?.replicas?.find(v=>v.id===e.id),status=st??ex??sequential;
   check(!e.unexpected,'Replica not in study manifest.');
   for(const v of [st,ex,sequential].filter(Boolean)){
    check(v.id===e.id&&(!study||!v.exportId||v.exportId===study.exportId)&&['complete','pending','running','failed'].includes(v.status),'Replica status identity mismatch.');
    if(v.status==='complete')check(v.returnCode===0&&(!e.expected?.seed||v.seed===e.expected.seed),'Replica completion or seed mismatch.');
   }
   check([st,ex,sequential].filter(Boolean).every(v=>v.status===status?.status),'Replica status records disagree.');
   if(status&&status.status!=='complete'){r.status=status.status;r.note=status.error??'Replica has not completed.';continue;}
   const s=await json(r.source.get('summary.json')),f=r.source.get('history.csv')||r.source.get('moves.csv');
   if(!s||!f){r.status='Missing';continue;}
   check(f.size<=512*1024*1024,'Move log exceeds 512 MiB.');
   if(study?.energy_model?.initial_relaxation_policy){
    const rr=await json(index.get(c.base+'replicas/'+e.id+'/initial-relaxation.json'));
    check(rr?.policy===study.energy_model.initial_relaxation_policy&&rr.status==='converged'&&/^[a-f0-9]{64}$/.test(rr.relaxed_structure_sha256??''),'Missing or invalid shared relaxation provenance.');
    check(Object.keys(study.energy_model.fingerprints??{}).every(k=>rr.input_fingerprints?.[k]===study.energy_model.fingerprints[k]),'Preparation input fingerprints differ.');
    r.relaxation=rr;
   }
   if(c.discovery?.method==='dilute_energy_probe'){r.discovery=validatedProbe(await json(index.get(c.base+'replicas/'+e.id+'/discovery.json')),c.discovery,s,study);if(r.relaxation)check(r.discovery.initial_relaxation?.relaxed_structure_sha256===r.relaxation.relaxed_structure_sha256,'Probe and production relaxed geometries differ.');}
   check((stage==null||String(s.id)===String(stage))&&(c.temperature_K==null||near(s.temperature_K,c.temperature_K))&&(!c.delta_mu_eV||same(c.delta_mu_eV,s.delta_mu_eV)),'Stage differs from condition metadata.');
   if(plan)check(plan.kind===s.kind&&plan.attempts===s.attempts&&(!plan.referenceType||plan.referenceType===s.reference_type)&&(!plan.activeTypes||JSON.stringify([...plan.activeTypes].sort())===JSON.stringify([...s.active_types].sort())),'Stage differs from planned protocol.');
   if(system.atomCount!=null)check(system.atomCount===s.atom_count,'Atom count differs from manifest.');
   const seed=status?.stageSeeds?.[stage]??(study?.protocol?.find(p=>known(p.kind)||p.kind==='canonical_swap')?.id===stage?e.expected?.seed:null);
   if(seed!=null)check(s.seed===seed,'Stage seed mismatch.');
   validateInitialization(initialization,s.composition_initialization,s,e.id,r.relaxation);
   r.result=parse(await f.text(),s);r.status=r.result.verified?'Stage verified':'Partial';r.eligible=r.result.verified;r.note=r.eligible?(s.history_schema?'Scientific state history and summary agree; full trial proposals were not retained.':'Complete move log agrees with summary.'):'Incomplete move log; excluded.';
   if(status?.status==='complete'&&r.eligible)r.status='Complete';
   if(!Object.keys(system.typeMap).length)system.typeMap=s.element_by_type??{};
  }catch(err){r.eligible=false;r.status='Invalid';r.note=err.message;}
 }
 const eligible=rows.filter(r=>r.eligible);
 if(eligible.some(r=>!compatible(r.result.summary,eligible[0].result.summary,!!initialization)||r.relaxation?.relaxed_structure_sha256!==eligible[0].relaxation?.relaxed_structure_sha256))for(const r of eligible){r.eligible=false;r.status='Incompatible';r.note='Thermodynamic conditions or starting populations differ.';}
 const counts=new Map();for(const r of rows.filter(r=>r.eligible)){const s=r.result.summary.seed;counts.set(s,(counts.get(s)??0)+1);}
 for(const r of rows.filter(r=>r.eligible))if(counts.get(r.result.summary.seed)>1){r.eligible=false;r.status='Duplicate seed';r.note='Not an independent replica.';}
 const valid=rows.filter(r=>r.eligible),s=valid[0]?.result.summary??rows.find(r=>r.result)?.result.summary;
 return {mode:'known',c,rows,valid,s,system,stage,base:c.base,study,initialization,initial_relaxation:valid[0]?.relaxation??null,discovery:c.discovery?.method==='dilute_energy_probe'?valid[0]?.discovery??null:c.discovery??null,metadata,study_intent};
}
async function readCalibration(set,c){
 const {index}=set,base=c.calDir??c.base+'calibration/';
 const raw=await json(index.get(base+'calibration.json')),status=await json(index.get(c.base+'calibration-status.json')),config=await json(index.get(base+'calibration-config.json'));
 if(!raw){
  const f=index.get(base+'iteration-trace.jsonl');
  if(f&&config?.active_atom_count&&f.size<=8*1024*1024){
   const records=[];for(const line of (await f.text()).trim().split(/\r?\n/)){try{records.push(JSON.parse(line));}catch{break;}}
   if(records.length){
    const sampled=records.filter(q=>q.status==='sampled').sort((a,b)=>Number(b.qualified)-Number(a.qualified)||a.max_error_with_uncertainty-b.max_error_with_uncertainty);
    const best=sampled[0]??null,partial={...config,schema:'simsforge.sgc-calibration.v1',status:'budget_exhausted',reason:'Partial iteration trace; final report not imported. No calibrated chemical potentials are certified.',iterations:records.length,records,best_candidate:best,delta_mu_eV:null,candidate_delta_mu_eV:best?.delta_mu_eV??null,required_confirmations:config.required_confirmations??2};
    return {mode:'calibrate',study_intent:'calibration',c,base,status:status?.status==='failed'?'failed':'partial',raw:partial,result:C.calibration(partial),config,certified:false};
   }
  }
  return {mode:'calibrate',study_intent:'calibration',c,base,status:status?.status==='failed'?'failed':'missing',note:status?.error??'No final calibration report imported.',config};
 }
 const result=C.calibration(raw);
 check((c.temperature_K==null||near(raw.temperature_K,c.temperature_K))&&(!c.target_fractions||same(c.target_fractions,raw.target_fractions)),'Calibration report differs from condition metadata.');
 if(status){check(status.id===c.id&&['converged','unconverged','failed'].includes(status.status),'Calibration status identity mismatch.');check((status.status==='converged')===(raw.status==='converged')&&(status.returnCode===0)===(raw.status==='converged'),'Calibration report and job status disagree.');}
 return {mode:'calibrate',study_intent:'calibration',c,base,status:raw.status,raw,result,config,certified:raw.status==='converged'};
}
async function read(set,c){try{return set.mode==='known'?await readKnown(set,c):await readCalibration(set,c);}catch(e){return {mode:set.mode,study_intent:studyIntent(set,c),c,status:'invalid',note:e.message};}}
async function sampling(set,d,iteration){
 const rec=d.raw.records[iteration-1],prefix='iteration-'+String(iteration).padStart(3,'0'),folder=rec.sampling_folder??(set.index.has(d.base+prefix+'-full/sampling.json')?prefix+'-full':prefix);
 check(folder===prefix||folder===prefix+'-full','Invalid sampling folder provenance.');
 const base=d.base+folder+'/',f=set.index.get(base+'occupancy.csv'),meta=await json(set.index.get(base+'sampling.json')),types=d.result.species.map(s=>s.type);
 if(!f||!meta)return null;
 check(f.size<=64*1024*1024&&same(meta.delta_mu_eV,rec.delta_mu_eV)&&Array.isArray(meta.replicas)&&meta.replicas.length>0,'Invalid calibration sampling metadata.');
 const map=new Map();
 for(const r of meta.replicas){check(integer(r.replica,1)&&!map.has(r.replica)&&integer(r.samples,0)&&integer(r.production_attempts,0)&&integer(r.burn_attempts)&&integer(r.seed)&&integer(r.transmutation_attempts)&&integer(r.accepted_transmutations_including_burn)&&r.accepted_transmutations_including_burn<=r.transmutation_attempts&&integer(r.canonical_attempts)&&integer(r.accepted_swaps)&&r.accepted_swaps<=r.canonical_attempts&&r.transmutation_attempts+r.canonical_attempts===r.burn_attempts+r.production_attempts,'Invalid sampling replica counts.');map.set(r.replica,{...r,points:[]});}
 const source=await f.text();if([...map.values()].every(r=>r.samples===0)&&source.trim().split(/\r?\n/).length===1)return [...map.values()];
 const cs=csv(source,['replica','post_burn_attempt',...types.map(String)]);
 for(const [i,line] of cs.rows.entries()){const r=cs.read(line,i),q=map.get(num(r('replica'))),x=num(r('post_burn_attempt')),values=types.map(t=>num(r(String(t))));check(q&&integer(x,1)&&x<=q.production_attempts&&x>(q.points.at(-1)?.x??0)&&values.every(v=>finite(v)&&v>=0&&v<=1)&&near(sum(values),1),'Invalid calibration occupancy record.');q.points.push({x,values});}
 const rows=[...map.values()];
 if(meta.schema==='simsforge.calibration-sampling.v2'){check(integer(meta.sample_every_attempts,1)&&rows.every(r=>r.sample_every_attempts===meta.sample_every_attempts&&r.points.every((p,i)=>p.x===(i+1)*meta.sample_every_attempts)),'Calibration sample cadence differs from metadata.');if(rec.replica_seeds)check(rec.replica_seeds.length===rows.length&&rows.every((r,i)=>r.seed===rec.replica_seeds[i])&&rec.sample_every_attempts===meta.sample_every_attempts,'Calibration sample seeds or cadence differ from report.');}
 check(rows.every(r=>r.points.length===r.samples)&&new Set(rows.map(r=>r.seed)).size===rows.length,'Calibration sampling counts or independent seeds disagree.');
 if(rec.status==='sampled'){
  const used=rec.snapshots_used_per_chain??rows[0].samples;
  check(integer(used,1)&&rows.every(r=>r.samples>=used)&&(!rec.independent_chains||rec.independent_chains===rows.length)&&(!rec.snapshots_per_chain||rows.every(r=>r.samples===rec.snapshots_per_chain)),'Calibration sample count differs from report.');
  for(const [i,t] of types.entries())check(near(stats(rows.flatMap(r=>r.points.slice(0,used).map(p=>p.values[i]))).mean,rec.mean_fractions[t]),'Complete-block occupancy mean differs from calibration report.');
 }
 return rows;
}
async function correlatedSummary(d){
 const rows=d.valid??[],s=d.s,types=s?.active_types??[];
 if(!rows.length||!types.length)return null;
 // Bound memory without thinning or replacing missing history by invented samples.
 const total=rows.reduce((n,r)=>n+Math.ceil(r.result.n/2),0);
 if(total*types.length>8000000||total>500000||types.length>16)return {schema:'simsforge.sgc-correlated-sampling.v1',window:'final_half_post_attempts',reliable:false,reason:'History exceeds browser correlation budget; use per-observable statistics.'};
 if(rows.some(r=>r.result.n<2))return {schema:'simsforge.sgc-correlated-sampling.v1',window:'final_half_post_attempts',reliable:false,reason:'Insufficient retained observations.'};
 const chains=rows.map(r=>{const q=r.result,start=Math.floor(q.n/2)+1;return {id:r.id,seed:q.summary.seed,arrays:types.map(t=>Float64Array.from({length:q.n-start+1},(_,i)=>q.compAt(t,start+i)/100))};});
 return new Promise(resolve=>{
  let worker;try{worker=new Worker('statistics-worker.js?v=4');}catch(e){resolve(null);return;}
  const finish=v=>{clearTimeout(timer);worker.terminate();resolve(v);};
  const timer=setTimeout(()=>finish(null),120000);
  worker.onerror=()=>finish(null);worker.onmessage=({data})=>finish(data.error?null:data);
  worker.postMessage({sgc:{chains,types,temperature:s.temperature_K,activeCount:s.active_atom_count,reference:s.reference_type}},chains.flatMap(c=>c.arrays.map(a=>a.buffer)));
 });
}
function summarize(d){
 if(d.mode==='calibrate')return {id:d.c.id,study_intent:'calibration',status:d.status,certified:!!d.certified,temperature:d.c.temperature_K??d.raw?.temperature_K,target:d.c.target_fractions??d.raw?.target_fractions,raw:d.raw,note:d.note};
 const v=d.valid??[],s=d.s;
 return {id:d.c.id,study_intent:d.study_intent,status:d.status??(v.length===d.rows.length?'verified':v.length?'partial':d.rows.some(r=>r.status==='Invalid'||r.status==='failed')?'failed':'missing'),verified:v.length,expected:d.rows?.length??d.c.replicaCount??0,temperature:s?.temperature_K??d.c.temperature_K,mu:s?.delta_mu_eV??d.c.delta_mu_eV,reference:s?.reference_type??null,types:s?.active_types??[],labels:d.system?.typeMap??{},composition:Object.fromEntries((s?.active_types??[]).map(t=>[t,stats(v.map(r=>r.result.late(x=>r.result.compAt(t,x))))])),potential:stats(v.map(r=>r.result.late(x=>r.result.potential[x]/s.atom_count))),diagnostics:conditionDiagnostics(d),discovery:d.discovery??undefined,note:d.note};
}
const api={discover,read,parse,sampling,summarize,correlatedSummary,stats,label,conditionDiagnostics,validateInitialization,studyIntent,conditionHealth,intentLabel:I.intentLabel};
root.SFSGCResults=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
