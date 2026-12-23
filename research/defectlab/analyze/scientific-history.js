/* Exact scientific state history: no trial energies, random numbers or atom
   IDs are fabricated. Rejected states are carried forward by definition.
   Legacy full-audit readers remain independent. */
(function(root){
'use strict';
const SCHEMA='simsforge.mc-state-history.v1';
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
const finite=Number.isFinite,integer=(x,min=0)=>Number.isSafeInteger(x)&&x>=min;
const num=x=>x!==''&&x!=null&&finite(Number(x))?Number(x):NaN;
const near=(a,b)=>finite(a)&&finite(b)&&Math.abs(a-b)<=Math.max(1e-7,Math.abs(a)*1e-11,Math.abs(b)*1e-11);
const sum=a=>a.reduce((s,v)=>s+v,0);
const validPop=p=>p&&Object.keys(p).length&&Object.entries(p).every(([t,v])=>/^[1-9]\d*$/.test(t)&&integer(v));
const same=(a,b)=>validPop(a)&&validPop(b)&&Object.keys(a).length===Object.keys(b).length&&Object.keys(a).every(t=>a[t]===b[t]);
const file=g=>g.get('history.csv')||g.get('moves.csv');
const isHistory=s=>s?.history_schema===SCHEMA;
function parse(text,s){
 check(isHistory(s)&&s.schema==='simsforge.mc-stage-summary.v1','Scientific history requires its matching stage summary.');
 check(typeof s.kind==='string'&&s.move_trace==='history.csv.gz','Invalid scientific stage identity.');
 const kind=s.kind,sgc=['sgc_transmute','hybrid_c_sgc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc'].includes(kind),
 gc=['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc'].includes(kind),
 canonical=['canonical_swap','hybrid_c_sgc','hybrid_c_gcmc','hybrid_c_sgc_gcmc'].includes(kind),
 hybrid=kind.startsWith('hybrid_'),siteAware=kind==='canonical_swap'&&s.site_canonical===true;
 check(sgc||gc||canonical,'Unsupported scientific MC ensemble.');
 check(integer(s.attempts,1)&&s.attempts<=2000000&&integer(s.seed)&&finite(s.temperature_K)&&s.temperature_K>0&&finite(s.initial_energy_eV)&&finite(s.final_energy_eV),'Invalid stage summary.');
 const lines=text.trimEnd().split(/\r?\n/),head=lines.shift().replace(/^\uFEFF/,'').split(','),
 ix=Object.fromEntries(head.map((v,i)=>[v,i]));
 const required=['attempt','decision','state_E_eV',...(hybrid?['move_family','old_type','proposed_type','proposal','site_id']:[]),
  ...(!hybrid&&sgc?['old_type','proposed_type']:[]),...(!hybrid&&gc?['proposal','site_id']:[]),...(siteAware?['site_move_family']:[])];
 check(new Set(head).size===head.length&&head.length===required.length&&required.every(v=>head.includes(v)),'Invalid scientific history columns.');
 const n=lines.length;
 check(n>=1&&n<=s.attempts,'Invalid scientific history length.');
 const pop={...(s.type_populations_initial??{})},active=sgc?s.active_types:[],mu=sgc?s.delta_mu_eV:{};
 if(sgc||canonical){
  check(integer(s.atom_count,1)&&validPop(pop)&&validPop(s.type_populations_final)&&sum(Object.values(pop))===s.atom_count,'Invalid host populations.');
 }
 if(sgc){
  check(Array.isArray(active)&&active.length>=2&&active.length<=256&&new Set(active).size===active.length&&active.every(t=>integer(t,1)&&Object.hasOwn(pop,t))&&active.includes(s.reference_type)&&mu&&Object.keys(mu).length===active.length&&active.every(t=>finite(mu[t]))&&mu[s.reference_type]===0,'Invalid active species or relative chemical potentials.');
  check(integer(s.active_atom_count,1)&&sum(active.map(t=>pop[t]))===s.active_atom_count&&s.spectator_atom_count===s.atom_count-s.active_atom_count,'Invalid active population.');
 }
 if(canonical){
  check(Array.isArray(s.swap_types)&&s.swap_types.length>=(siteAware?1:2)&&(siteAware||s.swap_types.length===2)&&new Set(s.swap_types).size===s.swap_types.length&&s.swap_types.every(t=>integer(t,1)&&Object.hasOwn(pop,t)&&(sgc?active.includes(t):siteAware||pop[t]>0)),'Invalid swap types.');
  if(sgc)check(finite(s.swap_move_fraction)&&s.swap_move_fraction>0&&s.swap_move_fraction<1,'Invalid swap fraction.');
 }
 const capacity=gc?s.initial_catalog_sites:0,muGC=gc?s.mu_eV:0;
 let N=gc?s.initial_interstitials:0;
 if(gc){
  check(integer(capacity,1)&&s.final_catalog_sites===capacity&&integer(s.host_atoms,1)&&integer(s.interstitial_type,1)&&integer(N)&&N<=capacity&&finite(muGC)&&(!sgc||!active.includes(s.interstitial_type))&&(!canonical||!s.swap_types.includes(s.interstitial_type)),'Invalid fixed-site reservoir.');
  if(hybrid)check(N===0&&s.host_atoms===s.atom_count&&s.gc_move_fraction>0&&s.gc_move_fraction<1,'Invalid hybrid host or GC fraction.');
 }
 const energy=new Float64Array(n+1),potential=new Float64Array(n+1),accepted=new Uint32Array(n+1),
  families=Object.fromEntries([...(sgc?['sgc']:[]),...(canonical?['canonical']:[]),...(gc?['gcmc']:[])].map(k=>[k,{attempts:new Uint32Array(n+1),accepted:new Uint32Array(n+1),unavailable:new Uint32Array(n+1)}])),
  changes=Object.fromEntries(Object.entries(pop).map(([t,v])=>[t,[[0,v]]])),
  moveFamilies=siteAware?{substitutional:{attempts:0,accepted:0,rejected:0,unavailable:0},interstitial:{attempts:0,accepted:0,rejected:0,unavailable:0}}:null,
  siteState=new Map(),occupancy=gc?[{x:0,y:N}]:null;
 let work=sum(active.map(t=>mu[t]*pop[t])),insert=0,del=0,excluded=0,hard=0;
 energy[0]=s.initial_energy_eV;potential[0]=energy[0]-work-muGC*N;
 for(let x=1;x<=n;x++){
  const cells=lines[x-1].split(','),r=k=>cells[ix[k]],fail=m=>check(false,'Attempt '+x+': '+m);
  if(cells.length!==head.length||num(r('attempt'))!==x)fail('missing or malformed attempt.');
  const family=hybrid?r('move_family'):sgc?'sgc':gc?'gcmc':'canonical',d=r('decision'),ok=d==='accepted',
   isExcluded=['excluded','rejected_hard_conflict','hard_exclusion'].includes(d);
  if(!Object.hasOwn(families,family)||(!ok&&d!=='rejected'&&d!=='unavailable'&&!isExcluded)||isExcluded&&family!=='gcmc'||d==='unavailable'&&(family!=='canonical'||!siteAware&&!sgc))fail('invalid move family or decision.');
  const u=ok?num(r('state_E_eV')):energy[x-1];
  if(!finite(u)||!ok&&r('state_E_eV')!=='')fail('invalid accepted-state energy encoding.');
  if(family==='sgc'){
   const a=num(r('old_type')),b=num(r('proposed_type'));
   if(!active.includes(a)||!active.includes(b)||a===b||pop[a]<1||hybrid&&(r('proposal')!=='transmute'||r('site_id')!==''))fail('invalid directed transmutation.');
   if(ok){pop[a]--;pop[b]++;changes[a].push([x,pop[a]]);changes[b].push([x,pop[b]]);work+=mu[b]-mu[a];}
  }else if(family==='canonical'){
   if(hybrid){
    const a=num(r('old_type')),b=num(r('proposed_type'));
    if(a!==s.swap_types[0]||b!==s.swap_types[1]||r('proposal')!=='swap'||r('site_id')!==''||(d==='unavailable')!==(pop[a]===0||pop[b]===0))fail('invalid canonical population or proposal.');
   }
   if(siteAware){
    const f=r('site_move_family');
    if(!Object.hasOwn(moveFamilies,f)||f==='substitutional'&&d==='unavailable')fail('invalid site-aware move.');
    moveFamilies[f].attempts++;moveFamilies[f][d]++;
   }
  }else{
   const site=r('site_id'),proposal=r('proposal'),dn=proposal==='insert'?1:proposal==='delete'?-1:0;
   if(!dn||!/^[A-Za-z0-9_.-]{1,128}$/.test(site)||hybrid&&(r('old_type')!==''||r('proposed_type')!=='')||d==='unavailable'||isExcluded&&dn!==1)fail('invalid fixed-site proposal.');
   const before=dn===-1;
   if(siteState.has(site)&&siteState.get(site)!==before||!siteState.has(site)&&s.initial_interstitials===0&&before)fail('inconsistent site occupancy.');
   siteState.set(site,ok?!before:before);
   if(siteState.size>capacity)fail('site count exceeds catalog.');
   if(ok){N+=dn;if(dn>0)insert++;else del++;occupancy.push({x,y:N});}
   if(N<0||N>capacity)fail('occupancy outside catalog.');
   if(isExcluded){excluded++;hard++;}
  }
  energy[x]=u;potential[x]=u-work-muGC*N;accepted[x]=accepted[x-1]+(ok?1:0);
  if(!finite(potential[x]))fail('nonfinite ensemble potential.');
  for(const [k,f] of Object.entries(families)){f.attempts[x]=f.attempts[x-1]+(k===family?1:0);f.accepted[x]=f.accepted[x-1]+(k===family&&ok?1:0);f.unavailable[x]=f.unavailable[x-1]+(k===family&&d==='unavailable'?1:0);}
 }
 const complete=n===s.attempts,sg=families.sgc,ca=families.canonical,g=families.gcmc;
 if(complete){
  check(near(energy[n],s.final_energy_eV),'Final state energy differs from summary.');
  if(sgc||canonical)check(same(pop,s.type_populations_final),'Final host populations differ from summary.');
  if(sgc)check(s.accepted_transmutations===sg.accepted[n]&&s.rejected_transmutations===sg.attempts[n]-sg.accepted[n],'Transmutation counts differ from summary.');
  if(canonical)check(s.accepted_swaps===ca.accepted[n]&&s.rejected_swaps===ca.attempts[n]-ca.accepted[n]-(sgc?ca.unavailable[n]:0)&&(!sgc||s.unavailable_swaps===ca.unavailable[n]),'Canonical counts differ from summary.');
  if(siteAware)for(const [f,v] of Object.entries(moveFamilies))for(const [k,count] of Object.entries(v))check(s.move_families?.[f]?.[k]===count,'Site-aware move counts differ from summary.');
  if(gc){
   check(N===s.final_interstitials&&insert===s.accepted_insertions&&del===s.accepted_deletions&&hard===s.rejected_hard_conflicts,'GC counts differ from summary.');
   if(Array.isArray(s.final_occupancy)){
    const filled=new Set(s.final_occupancy.map(v=>v.site_id));
    check(filled.size===N&&[...siteState].every(([k,v])=>filled.has(k)===v),'Final site occupancy differs from summary.');
   }
  }
  if(hybrid)check((!sgc||s.sgc_attempts===sg.attempts[n])&&(!canonical||s.canonical_attempts===ca.attempts[n])&&s.gcmc_attempts===(g?.attempts[n]??0),'Move family counts differ from summary.');
 }
 const countAt=(t,x)=>{const a=changes[t];if(!a||x<0||x>n)return NaN;let l=0,h=a.length-1;while(l<h){const m=Math.ceil((l+h)/2);if(a[m][0]<=x)l=m;else h=m-1;}return a[l][1];};
 const populationAt=x=>Object.fromEntries(Object.keys(changes).map(t=>[t,countAt(t,x)])),
  compAt=(t,x)=>100*countAt(t,x)/s.active_atom_count;
 const acceptance=(family,x,w)=>{const f=families[family],k=Math.max(0,x-w),a=f.attempts[x]-f.attempts[k];return a?100*(f.accepted[x]-f.accepted[k])/a:NaN;};
 const average=(fn,start,end)=>{let v=0;for(let x=start;x<=end;x++)v+=fn(x);return v/(end-start+1);};
 const late=fn=>average(fn,Math.floor(n/2)+1,n);
 const diagnostics=()=>{
  const w=Math.floor(n/5);if(w<100)return {pass:false,reason:'Fewer than 100 attempts per diagnostic block'};
  const block=fn=>[2,3,4].map(k=>average(fn,k*w+1,k===4?n:(k+1)*w)),range=a=>Math.max(...a)-Math.min(...a);
  const y=range(block(x=>potential[x]/s.atom_count)),c=Math.max(...active.map(t=>range(block(x=>compAt(t,x)))));
  const a=[3,4].map(k=>acceptance('sgc',k===4?n:(k+1)*w,k===4?n-k*w:w));
  return {potentialRange:y,compositionRange:c,acceptanceChange:Math.abs(a[1]-a[0]),pass:y<=.001&&c<=1&&a.every(v=>v>0)&&Math.abs(a[1]-a[0])<=2};
 };
 if(occupancy&&occupancy.at(-1).x<n)occupancy.push({x:n,y:N});
 return {summary:s,n,verified:complete,energy,potential,accepted,families,moveFamilies,countAt,compAt,populationAt,acceptance,late,diagnostics,changes,occupancy,insert,del,excluded};
}
root.SFScientificHistory={parse,file,isHistory};if(typeof module!=='undefined')module.exports=root.SFScientificHistory;
})(globalThis);
