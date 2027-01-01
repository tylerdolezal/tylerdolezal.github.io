/* Read-only analysis of native simsForge MC and NEB result files. */
(function(root){
'use strict';
const MAX_BYTES=32*1024*1024, MAX_ROWS=250000;
const fail=m=>{throw Error(m)};
const number=s=>/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(String(s))&&Number.isFinite(+s)&&Math.abs(+s)<1e90 ? +s : fail('A required result value is not a finite number.');
const int=(s,min=0)=>{const n=number(s);return Number.isSafeInteger(n)&&n>=min?n:fail('Invalid step, population, or image number.');};
const own=(x,k)=>Object.hasOwn(x??{},k);
const speciesName=(m,t)=>typeof m?.[t]==='string'&&/^[A-Z][a-z]{0,2}$/.test(m[t])?m[t]:'Type '+t;
const near=(a,b)=>Math.abs(a-b)<=Math.max(1e-7,Math.abs(a)*1e-11,Math.abs(b)*1e-11);
function csv(text,required=[]){
 const lines=text.trim().split(/\r?\n/);
 if(lines.length<2||lines.length>MAX_ROWS+1)fail('The CSV must contain 1–250,000 result rows.');
 const columns=lines.shift().replace(/^\uFEFF/,'').split(',').map(x=>x.trim()), index=new Map(columns.map((v,i)=>[v,i]));
 if(index.size!==columns.length||!required.every(x=>index.has(x)))fail('The result CSV is missing required columns or has duplicates.');
 return {has:x=>index.has(x), rows:lines.map((l,i)=>{
  const cells=l.split(',').map(x=>x.trim());
  if(cells.length!==columns.length)fail('Incomplete result CSV row '+(i+2)+'.');
  return key=>cells[index.get(key)];
 })};
}
const kinds={
 canonical_swap:['Canonical swaps','U','Potential energy U (eV)'],
 fixed_site_gcmc:['Fixed-site GCMC','U − μN','Grand-canonical potential U − μN (eV)'],
 sgc_transmute:['Semi-grand canonical MC','U − ΣᵢΔμᵢNᵢ','Semi-grand potential U − ΣᵢΔμᵢNᵢ (eV)']
};
function mc(text, summary=null, sampled=false){
 if(sampled){
  const cs=csv(text,['potential_eV','attempted','accepted']);
  let step=-1,acc=0;
  const points=cs.rows.map(r=>{
   const x=int(r('attempted')),y=number(r('potential_eV')),a=int(r('accepted'));
   if(x<=step||a<acc||a>x)fail('Invalid sampled attempt or acceptance counters.');
   step=x;acc=a;return {x,y};
  });
  return {type:'mc',label:'Canonical swaps · sampled LAMMPS thermo',symbol:'U',yLabel:kinds.canonical_swap[2],points,attempts:step,
   accepted:acc,confirmed:false,note:'The x-axis is the cumulative swap-attempt counter, not the MD timestep. The benchmark saved periodic samples, not one row per attempt.'};
 }
 const cs=csv(text,['state_E_eV','decision']);
 const integrated=cs.has('attempt'),stepKey=integrated?'attempt':'step';
 if(!cs.has(stepKey))fail('No MC attempt counter was found.');
 const type=cs.has('N_after')?'fixed_site_gcmc':cs.has('old_type')?'sgc_transmute':'canonical_swap';
 if(summary?.schema==='simsforge.mc-stage-summary.v1'&&summary.kind!==type)fail('The move log and summary describe different ensembles.');
 if(type==='sgc_transmute'&&summary?.schema!=='simsforge.mc-stage-summary.v1')fail('Semi-grand results need the matching summary.json to recover relative chemical potentials and starting counts.');
 if(type==='fixed_site_gcmc'&&typeof summary?.mu_eV!=='number')fail('Fixed-site GCMC needs the matching summary.json containing its chemical potential.');
 if(!integrated&&!(type==='fixed_site_gcmc'&&cs.has('site_id')))fail('This per-move result format is unsupported.');
 if(type==='canonical_swap'&&!cs.has('atom_id_1'))fail('The CSV does not look like a simsForge canonical move log.');
 const mu=type==='fixed_site_gcmc'?number(summary.mu_eV):null;
 const isSgc=type==='sgc_transmute';
 let pop,composition=null,chem=0;
 if(isSgc){
  const active=summary.active_types,dm=summary.delta_mu_eV,counts=summary.type_populations_initial;
  if(!Array.isArray(active)||active.length<2||active.length>256||new Set(active).size!==active.length||
    !active.includes(summary.reference_type)||dm?.[summary.reference_type]!==0||
    !active.every(t=>Number.isSafeInteger(t)&&t>0&&own(dm,t)&&typeof dm[t]==='number'&&own(counts,t)))
   fail('Invalid semi-grand chemical potentials or active populations.');
  pop=new Map(active.map(t=>[t,int(counts[t])]));
  const activeCount=int(summary.active_atom_count,1);
  if([...pop.values()].reduce((a,b)=>a+b,0)!==activeCount)fail('Active populations do not match the stage summary.');
  composition={activeCount,reference:summary.reference_type,species:active.map(t=>({type:t,label:speciesName(summary.element_by_type,t),deltaMu:dm[t],initial:pop.get(t),changes:[{x:0,count:pop.get(t)}]}))};
  chem=[...pop].reduce((u,[t,n])=>u+number(dm[t])*n,0);
 }
 const speciesByType=new Map((composition?.species??[]).map(sp=>[sp.type,sp]));
 const points=[],logged=cs.rows.length;
 let prior=null,priorU=null,priorN=null,accepted=0,excluded=0;
 for(const r of cs.rows){
  const x=int(r(stepKey),1), U=number(r('state_E_eV')), decision=r('decision');
  const ok=decision==='accepted';
  if(!ok&&decision!=='rejected'&&!(type==='fixed_site_gcmc'&&['excluded','rejected_hard_conflict'].includes(decision)))
    fail('Unsupported MC move decision: '+decision);
  if(prior!==null&&x!==prior+1||prior===null&&integrated&&x!==1)fail('Per-move attempts must be consecutive and an integrated stage must start at attempt 1.');
  if(priorU!==null&&!ok&&!near(U,priorU))fail('A rejected attempt changed the recorded state energy.');
  if(ok)accepted++;else if(decision!=='rejected')excluded++;
  let subtraction=0, initSub=0;
  if(type==='fixed_site_gcmc'){
   const n=int(r('N_after')),before=int(r('N_before')),direction=r(integrated?'proposal':'proposed');
   if(!['insert','delete'].includes(direction)||(priorN!==null&&priorN!==before)||n-before!==(ok?(direction==='insert'?1:-1):0))fail('Fixed-site populations do not agree with the recorded moves.');
   if(prior===null&&own(summary,'initial_interstitials')&&before!==summary.initial_interstitials)fail('The starting occupancy does not match the stage summary.');
   priorN=n;subtraction=mu*n;initSub=mu*before;
  }
  if(isSgc){
   const old=int(r('old_type'),1),next=int(r('proposed_type'),1),current=int(r('state_type'),1);
   if(old===next||!pop.has(old)||!pop.has(next)||pop.get(old)<1||current!==(ok?next:old))fail('Invalid semi-grand transmutation.');
   const dm=summary.delta_mu_eV, delta=number(dm[next])-number(dm[old]);
   if(!near(delta,number(r('delta_mu_new_minus_old_eV'))))fail('The move chemical potentials do not match the stage summary.');
   initSub=chem;
   if(ok){
    pop.set(old,pop.get(old)-1);pop.set(next,pop.get(next)+1);chem+=delta;
    for(const t of [old,next])speciesByType.get(t).changes.push({x,count:pop.get(t)});
   }
   if(pop.get(old)!==int(r('old_type_count_after'))||pop.get(next)!==int(r('proposed_type_count_after')))
    fail('Reconstructed populations do not match the logged post-move counts.');
   subtraction=chem;
  }
  if(prior===null&&integrated&&typeof summary?.initial_energy_eV==='number'){
   points.push({x:0,y:number(summary.initial_energy_eV)-initSub});
   if(!ok&&!near(U,summary.initial_energy_eV))fail('The first rejected move changed the starting energy.');
  }
  const y=U-subtraction;
  if(!Number.isFinite(y))fail('The resulting ensemble potential is not finite.');
  points.push({x,y});
  prior=x;priorU=U;
 }
 const isSummary=summary?.schema==='simsforge.mc-stage-summary.v1';
 if(isSummary&&int(summary.attempts,1)<prior)fail('The stage summary has fewer attempts than the move log.');
 const confirmed=isSummary&&prior===summary.attempts;
 if(confirmed){
  if(!near(priorU,number(summary.final_energy_eV)))fail('The final move energy does not match the summary.');
  if(isSgc&&[...pop].some(([i,n])=>summary.type_populations_final?.[i]!==n))fail('Final type populations do not match the summary.');
  if(type==='fixed_site_gcmc'&&priorN!==summary.final_interstitials)fail('Final interstitial count does not match the summary.');
 }
 if(!integrated&&own(summary,'final_H')&&summary.cumulative_steps===prior&&summary.final_H!==priorN)fail('Final interstitial count differs from the benchmark summary.');
 const note=(confirmed?'':'Unverified stage completion. The imported trace alone does not establish completion. ')+
 'The trace uses the state after each attempted move, including rejections'+(type==='fixed_site_gcmc'?' and site exclusions. N counts only the tracked interstitials.':'.')+
 (isSgc?' Relative chemical potentials use the reference type in the stage summary; compare separate runs only with a consistent reference.':'');
 return {type:'mc',label:kinds[type][0],symbol:kinds[type][1],yLabel:kinds[type][2],points,attempts:prior,accepted,excluded,
  logged,confirmed,note,composition,stage:summary?.id??null,temperature:summary?.temperature_K??null,statusSummary:confirmed?'Stage completed as recorded.':''};
}
function hybrid(text,s){
 const active=s?.active_types,dm=s?.delta_mu_eV,counts=s?.type_populations_initial;
 if(s?.schema!=='simsforge.mc-stage-summary.v1'||s.kind!=='hybrid_sgc_gcmc'||
    !Array.isArray(active)||active.length<2||active.length>256||new Set(active).size!==active.length||
    !active.includes(s.reference_type)||active.includes(s.interstitial_type)||!Number.isSafeInteger(s.interstitial_type)||s.interstitial_type<1||
    dm?.[s.reference_type]!==0||!active.every(t=>Number.isSafeInteger(t)&&t>0&&typeof dm[t]==='number'&&own(counts,t)))
  fail('Hybrid SGC/GC results need the matching summary and disjoint substitutional and interstitial species.');
 const mu=number(s.mu_eV),pop=new Map(active.map(t=>[t,int(counts[t])])),activeCount=int(s.active_atom_count,1);
 if([...pop.values()].reduce((a,b)=>a+b,0)!==activeCount||int(s.host_atoms,1)<activeCount)fail('Hybrid substitutional populations do not sum to the active site count.');
 const composition={activeCount,reference:s.reference_type,species:active.map(t=>({type:t,label:speciesName(s.element_by_type,t),deltaMu:dm[t],initial:pop.get(t),changes:[{x:0,count:pop.get(t)}]}))};
 const species=new Map(composition.species.map(sp=>[sp.type,sp]));
 const cs=csv(text,['attempt','move_family','proposal','decision','atom_id','site_id','old_type','proposed_type','state_type','N_before','N_after',
  'old_type_count_after','proposed_type_count_after','delta_E_eV','chemical_work_eV','state_E_eV']);
 const capacity=int(s.initial_catalog_sites,1);
 let U=number(s.initial_energy_eV),N=int(s.initial_interstitials),chem=[...pop].reduce((a,[t,n])=>a+number(dm[t])*n,0);
 if(N>capacity)fail('Initial interstitial occupancy exceeds the fixed catalog.');
 const points=[{x:0,y:U-chem-mu*N}],occupancy=[{x:0,y:N}],occupancyBySite=new Map(),siteAtoms=new Map(),atomSites=new Map();
 let x=0,sgc=0,gc=0,trans=0,insert=0,del=0,excluded=0;
 for(const r of cs.rows){
  const i=int(r('attempt'),1),family=r('move_family'),proposal=r('proposal'),decision=r('decision'),ok=decision==='accepted';
  const isExcluded=['excluded','rejected_hard_conflict','hard_exclusion'].includes(decision);
  const u=number(r('state_E_eV')),after=int(r('N_after')),id=int(r('atom_id'),1);let work;
  if(i!==++x||int(r('N_before'))!==N||after>capacity||(!ok&&decision!=='rejected'&&!isExcluded)||
     (isExcluded&&family!=='gcmc')||(!ok&&!near(u,U)))fail('Hybrid attempt order, energy, or occupancy does not match the recorded state.');
  if(family==='sgc'){
   sgc++;
   const a=int(r('old_type'),1),b=int(r('proposed_type'),1),t=int(r('state_type'),1);
   if(proposal!=='transmute'||id>s.host_atoms||N!==after||a===b||!pop.has(a)||!pop.has(b)||pop.get(a)<1||t!==(ok?b:a))
    fail('A hybrid SGC move left the substitutional species pool or changed interstitial occupancy.');
   work=number(dm[b])-number(dm[a]);
   if(ok){
    trans++;pop.set(a,pop.get(a)-1);pop.set(b,pop.get(b)+1);chem+=work;
    for(const t of [a,b])species.get(t).changes.push({x,count:pop.get(t)});
   }
   if(pop.get(a)!==int(r('old_type_count_after'))||pop.get(b)!==int(r('proposed_type_count_after')))
    fail('Hybrid SGC population counts disagree with the move log.');
  }else if(family==='gcmc'){
   gc++;const site=r('site_id'),dn=proposal==='insert'?1:proposal==='delete'?-1:0;
   if(!dn||!/^[A-Za-z0-9_.-]{1,128}$/.test(site)||id<=s.host_atoms||id>s.host_atoms+capacity||
      (siteAtoms.has(site)&&siteAtoms.get(site)!==id)||(atomSites.has(id)&&atomSites.get(id)!==site)||after!==N+(ok?dn:0)||
      (isExcluded&&dn!==1)||(occupancyBySite.has(site)&&occupancyBySite.get(site)!==(dn===-1)))
    fail('Hybrid GC site proposal disagrees with the fixed-site occupancy.');
   if(!occupancyBySite.has(site)&&s.initial_interstitials===0&&dn===-1)fail('A hybrid GC move tried to delete from a previously empty site.');
   siteAtoms.set(site,id);atomSites.set(id,site);
   occupancyBySite.set(site,ok?dn===1:dn===-1);
   if(occupancyBySite.size>capacity)fail('Hybrid GC proposals exceed the fixed catalog size.');
   work=mu*dn;
   if(ok){if(dn>0)insert++;else del++;}
   if(isExcluded)excluded++;
  }else fail('Unrecognized hybrid MC move family.');
  if(!near(number(r('chemical_work_eV')),work)||ok&&!near(u-U,number(r('delta_E_eV'))))
   fail('Hybrid chemical work or accepted energy change disagrees with its move.');
  if(after!==N)occupancy.push({x,y:after});
  U=u;N=after;
  const y=U-chem-mu*N;
  if(!Number.isFinite(y))fail('The hybrid ensemble potential is not finite.');
  points.push({x,y});
 }
 if(occupancy.at(-1).x<x)occupancy.push({x,y:N});
 if(x!==s.attempts||sgc!==s.sgc_attempts||gc!==s.gcmc_attempts||
    !near(U,number(s.final_energy_eV))||N!==s.final_interstitials||trans!==s.accepted_transmutations||
    insert!==s.accepted_insertions||del!==s.accepted_deletions||
    [...pop].some(([t,n])=>n!==s.type_populations_final?.[t]))
  fail('Hybrid final counts and energy do not match the stage summary.');
 return {type:'mc',label:'Hybrid SGC/GC Monte Carlo',symbol:'U − ΣᵢΔμᵢNᵢ − μₓNₓ',
  yLabel:'Hybrid ensemble potential (eV)',points,attempts:x,accepted:trans+insert+del,excluded,confirmed:true,
  stage:s.id,temperature:s.temperature_K,composition,occupancy,interstitial:speciesName(s.element_by_type,s.interstitial_type),
  kernels:{sgc,gc,trans,insert,del},statusSummary:'Stage completed as recorded.',
  note:'Substitutional composition excludes the interstitial reservoir. GC occupancy counts only the selected insertion/deletion species.'};
}
function compositionPoints(composition,type,lastAttempt){
 const species=composition.species.find(sp=>sp.type===type);
 if(!species)fail('The requested species is not active in this MC result.');
 const points=[],y=count=>100*count/composition.activeCount;
 let prev;
 for(const item of species.changes){
  if(prev&&prev.x<item.x-1)points.push({x:item.x-1,y:y(prev.count)});
  points.push({x:item.x,y:y(item.count)});prev=item;
 }
 if(prev.x<lastAttempt)points.push({x:lastAttempt,y:y(prev.count)});
 return points;
}
const calibrationStatuses=['converged','budget_exhausted','insufficient_sampling','sampling_failed','stalled'];
function calibration(report){
 if(report?.schema!=='simsforge.sgc-calibration.v1')fail('Unsupported SGC calibration report schema.');
 const active=report.active_types,ref=report.reference_type;
 if(!Array.isArray(active)||active.length<2||active.length>256||new Set(active).size!==active.length||
    active.some(t=>!Number.isSafeInteger(t)||t<1)||!active.includes(ref))fail('Invalid calibration species or reference type.');
 function vector(raw,label,{fraction=false,normalized=false,gauge=false}={}){
  if(!raw||typeof raw!=='object'||Array.isArray(raw)||Object.keys(raw).length!==active.length||
    !active.every(t=>own(raw,t)&&typeof raw[t]==='number'))fail('Invalid calibration '+label+'.');
  const vals=active.map(t=>number(raw[t]));
  if(fraction&&vals.some(v=>v<0||v>1)||normalized&&!near(vals.reduce((a,b)=>a+b,0),1)||
    gauge&&raw[ref]!==0)fail('Invalid calibration '+label+'.');
  return vals;
 }
 const target=vector(report.target_fractions,'target fractions',{fraction:true,normalized:true}),
   tolerance=number(report.composition_tolerance),temperature=number(report.temperature_K);
 if(tolerance<=0||tolerance>1||temperature<=0)fail('Invalid calibration temperature or composition tolerance.');
 if(!calibrationStatuses.includes(report.status)||!Array.isArray(report.records)||report.records.length>1000||
    report.iterations!==report.records.length||report.records.length===0)fail('Invalid calibration status or iteration history.');
 const correlated=report.statistical_policy==='simsforge.sgc-correlated-sampling.v1';
 if(report.statistical_policy!=null&&!correlated)fail('Unsupported calibration statistical policy.');
 if(correlated&&(report.min_effective_samples_per_chain!==50||report.max_rank_split_rhat!==1.01||!Number.isFinite(report.uncertainty_z)||report.uncertainty_z<=0))fail('Invalid calibration screening policy.');
 const usedSeeds=new Set();
 const records=report.records.map((record,i)=>{
  if(record?.iteration!==i+1||!['sampled','sampling_failed','insufficient_sampling','watchdog_rejected'].includes(record.status))
   fail('Invalid calibration iteration number or outcome.');
  const dm=vector(record.delta_mu_eV,'relative chemical potentials',{gauge:true});
  const error=typeof record.error==='string'?record.error.slice(0,450):null;
  if(record.status!=='sampled')return {iteration:i+1,status:record.status,dm,error};
  const mean=vector(record.mean_fractions,'sampled mean fractions',{fraction:true,normalized:true});
  const band=vector(record.uncertainty_half_width,'uncertainty half widths');
  if(band.some(v=>v<0))fail('Calibration uncertainty cannot be negative.');
  const signed=vector(record.error_fractions,'signed composition errors');
  const score=Math.max(...mean.map((v,j)=>Math.abs(v-target[j])+band[j]));
  if(!signed.every((v,j)=>near(v,mean[j]-target[j]))||!near(score,number(record.max_error_with_uncertainty))||
     typeof record.qualified!=='boolean'||record.qualified&&score>tolerance+1e-7)fail('Calibration statistics disagree with the reported target or tolerance.');
  if(correlated){
   const diag=record.sampling_diagnostics,seeds=record.replica_seeds;
   if(!diag||Object.keys(diag).length!==active.length||!Array.isArray(seeds)||seeds.length!==record.independent_chains||seeds.length<2||seeds.some(s=>!Number.isSafeInteger(s)||s<0||usedSeeds.has(s))||new Set(seeds).size!==seeds.length)fail('Missing independent correlation evidence.');
   seeds.forEach(s=>usedSeeds.add(s));
   let reliable=true;
   for(const [j,t] of active.entries()){
    const d=diag[t];if(!d||!Array.isArray(d.chains)||d.chains.length!==seeds.length)fail('Invalid species correlation evidence.');
    const chainOK=d.chains.every(c=>c.status==='estimated'&&Number.isFinite(c.ess)&&c.ess>=50&&Number.isFinite(c.g)&&c.g>0&&Number.isFinite(c.mcse)&&c.mcse>=0&&c.n===record.snapshots_used_per_chain&&near(c.ess,c.n/c.g)&&c.cutoff<c.n/4);
    const ok=chainOK&&Number.isFinite(d.rhat)&&d.rhat<=1.01&&d.rhat>=0;
    if(d.reliable!==ok)fail('Calibration diagnostic flags disagree with evidence.');
    if(ok&&(!Number.isFinite(d.correlated_standard_error)||d.correlated_standard_error<0||!near(d.correlated_standard_error,Math.sqrt(d.chains.reduce((a,c)=>a+c.mcse*c.mcse,0))/seeds.length)||band[j]+1e-7<report.uncertainty_z*d.correlated_standard_error))fail('Reported uncertainty does not cover correlated MCSE.');
    reliable&&=ok;
   }
   if(record.sampling_reliable!==reliable||record.qualified&&!reliable)fail('Calibration qualification bypassed sampling screen.');
  }
  return {iteration:i+1,status:record.status,dm,mean,band,score,qualified:record.qualified,
    confirmations:int(record.confirmation_count),error};
 });
 const bestIndex=report.best_candidate==null?null:int(report.best_candidate.iteration,1)-1;
 const best=bestIndex==null?null:records[bestIndex];
 if(bestIndex!=null){
  if(best?.status!=='sampled')fail('The calibration best candidate does not identify a sampled evaluation.');
  if(correlated){const rawBest=report.records[bestIndex];for(const k of ['sampling_diagnostics','sampling_reliable','susceptibility_fraction_per_eV','uncertainty_half_width','replica_seeds','confirmation_count'])if(JSON.stringify(rawBest[k])!==JSON.stringify(report.best_candidate[k]))fail('Best candidate correlation evidence differs from sampled evaluation.');}
  const bestMean=vector(report.best_candidate.mean_fractions,'best achieved composition',{fraction:true,normalized:true});
  const bestMu=vector(report.best_candidate.delta_mu_eV,'best chemical potentials',{gauge:true});
  const rawMu=report.status==='converged'?report.delta_mu_eV:(report.candidate_delta_mu_eV??report.delta_mu_eV);
  const outputMu=rawMu==null?null:vector(rawMu,'reported chemical potentials',{gauge:true});
  if(!bestMean.every((v,j)=>near(v,best.mean[j]))||!bestMu.every((v,j)=>near(v,best.dm[j])&&(!outputMu||near(v,outputMu[j])))||
     report.status==='converged'&&!outputMu)
   fail('The calibration best candidate does not match the corresponding evaluation.');
 }else if(report.delta_mu_eV!=null||records.some(r=>r.status==='sampled'))fail('The calibration is missing its sampled best candidate.');
 const required=int(report.required_confirmations,1);
 if(correlated&&required<2)fail('Correlated calibration requires independent confirmation.');
 if(report.status==='converged'){
  if(!best||best!==records.at(-1)||!best.qualified||best.confirmations<required||
    records.length<required||!records.slice(-required).every(r=>r.qualified&&r.dm.every((v,j)=>v===best.dm[j])))
   fail('The calibration convergence claim does not match the recorded confirmations.');
 }
 return {type:'calibration',label:'SGC-MC composition calibration',status:report.status,
  reason:typeof report.reason==='string'?report.reason.slice(0,450):null,
  species:active.map((t,i)=>({type:t,label:speciesName(report.element_by_type,t),target:target[i],reference:t===ref})),
  activeCount:int(report.active_atom_count,1),temperature,tolerance,records,bestIndex,required,
  correlated,frozenBulk:report.calibration_type==='fixed_volume_frozen_bulk_SGC'};
}
function neb(text,summary=null){
 const cs=csv(text,['image','normalized_reaction_coordinate','energy_eV','energy_above_start_eV','climbing_image']);
 if(cs.rows.length<3||cs.rows.length>33)fail('Expected 3–33 NEB images, including both endpoints.');
 let prev=-1;
 const points=cs.rows.map((r,i)=>{
  const image=int(r('image'),1),x=number(r('normalized_reaction_coordinate')),y=number(r('energy_above_start_eV')),
   total=number(r('energy_eV')),climbing=int(r('climbing_image'));
  if(image!==i+1||x<0||x>1||x<prev||climbing>1)fail('NEB image order, coordinate or climbing flag is invalid.');
  prev=x;return {image,x,y,total,climbing:!!climbing};
 });
 if(points[0].x!==0||points.at(-1).x!==1||Math.abs(points[0].y)>1e-7)fail('The NEB profile does not start at zero or span the full normalized path.');
 const base=points[0].total;
 // Native replica energy columns have eight significant digits; barriers are printed
 // separately at higher cancellation-safe precision. Allow only that rounding scale.
 const scale=Math.max(...points.map(p=>Math.abs(p.total)));
 const printTolerance=scale>0?Math.max(1e-10,1.06*10**(Math.floor(Math.log10(scale))-7)):1e-10;
 if(points.some(p=>Math.abs(p.y-(p.total-base))>printTolerance))fail('The NEB CSV disagrees with its own relative energies.');
 const flagged=points.filter(p=>p.climbing);
 if(flagged.length>1)fail('The profile lists multiple climbing images.');
 const climber=flagged[0]?.image??null, warnings=[];
 let confirmed=false,standard=null,climb=null,tol=null,forward=null,reverse=null,regularSteps=null,climbingSteps=null;
 if(!summary)warnings.push('No neb_summary.json was supplied. The CSV is an unverified candidate profile; barriers are withheld.');
 else{
  if(summary.schema!=='simsforge.neb.v1'||summary.image_count!==points.length||summary.climbing_image!==climber)
    fail('The NEB summary does not match the imported profile.');
  standard=number(summary.standard_max_replica_force_eV_A);climb=number(summary.climbing_max_replica_force_eV_A);
  tol=number(summary.force_tolerance_eV_A);
  regularSteps=int(summary.standard_end_iteration);climbingSteps=int(summary.climbing_end_iteration)-regularSteps;
  if(standard<0||climb<0||tol<=0||climbingSteps<0)fail('The NEB summary has invalid force or iteration values.');
  if(Array.isArray(summary.warnings))warnings.push(...summary.warnings.filter(x=>typeof x==='string').map(x=>x.slice(0,450)));
  const exactlyIncreasing=points.every((p,i)=>i===0||p.x>points[i-1].x);
  if(standard>tol&&!warnings.some(x=>x.startsWith('The initial band')))warnings.push('The initial band did not meet force tolerance.');
  if(climb>tol&&!warnings.some(x=>x.startsWith('The climbing-image band')))warnings.push('The climbing-image band did not meet force tolerance.');
  if(!exactlyIncreasing||!(climber>1&&climber<points.length))warnings.push('The profile has invalid or repeated images or lacks an interior climbing image.');
  confirmed=summary.converged===true&&Array.isArray(summary.warnings)&&summary.warnings.length===0&&warnings.length===0&&
   typeof summary.forward_barrier_eV==='number'&&typeof summary.reverse_barrier_eV==='number'&&
   summary.forward_barrier_eV>0&&summary.reverse_barrier_eV>0;
  if(confirmed){
   const from=number(summary.forward_barrier_eV),back=number(summary.reverse_barrier_eV),top=points[climber-1].y;
   if(Math.abs(from-top)>printTolerance||Math.abs(back-(top-points.at(-1).y))>printTolerance||
      points.some(p=>p.y>top+printTolerance)){
    confirmed=false;warnings.push('The summary barriers do not agree with the imported image energies.');
   }else{forward=from;reverse=back;}
  }
  else if(!warnings.length)warnings.push('The summary does not confirm convergence and two valid barriers.');
 }
 return {type:'neb',points,confirmed,warnings,climber,tol,standard,climb,regularSteps,climbingSteps,forward,reverse,path:summary?.path_id??null,
    yLabel:'Energy relative to initial image (eV)',label:confirmed?'Converged NEB energy profile':'Candidate NEB energy profile'};
}
function resultGroups(files){
 const groups=new Map(),seen=new Set();
 for(const file of files){
  const path=file.webkitRelativePath||file.resultsRelativePath||file.name;
  if(!path||path.includes('\\')||path.split('/').some(p=>!p||p==='.'||p==='..'))fail('Invalid result file path.');
  const ix=path.lastIndexOf('/'),dir=path.slice(0,ix+1),name=path.slice(ix+1);
  if(!/^(?:(?:moves|history)\.csv|summary\.json|calibration\.json|swap-thermo\.csv|neb_profile\.csv|neb_summary\.json|neb-batch\.json|neb_image_\d+\.data)$/.test(name))continue;
  if(seen.has(path))fail('Duplicate result file paths. Select one folder or one matching pair of files.');
  seen.add(path);
  if(!groups.has(dir))groups.set(dir,new Map());
  groups.get(dir).set(name,file);
 }
 return groups;
}
function buildMenu(groups,claimed=new Set()){
 const menu=[];
 for(const [dir,g] of groups){
  const folder=dir?dir.slice(0,-1):'Selected files';
  if(!claimed.has(dir)&&(g.has('neb_profile.csv')||g.has('neb_summary.json')))menu.push({kind:'neb',folder,g,title:folder+' · NEB'});
  if(g.has('calibration.json'))menu.push({kind:'calibration',folder,g,title:folder+' · SGC-MC calibration'});
  if(g.has('moves.csv')||g.has('history.csv'))menu.push({kind:'mc',folder,g,title:folder+' · MC history'});
  if(g.has('swap-thermo.csv'))menu.push({kind:'sampled',folder,g,title:folder+' · canonical thermo'});
 }
 if(menu.length>200)fail('This selection contains more than 200 result sets. Choose a smaller folder.');
 return menu.sort((a,b)=>a.title.localeCompare(b.title,undefined,{numeric:true}));
}
async function fileText(file,label,max=MAX_BYTES){
 if(!file)fail('Missing '+label+'.');
 if(file.size>max)fail(label+' exceeds the '+Math.round(max/1048576)+' MiB browser limit.');
 return file.text();
}
async function json(file,name){
 if(!file)return null;
 const text=await fileText(file,name,2*1024*1024);
 try{const obj=JSON.parse(text);if(!obj||typeof obj!=='object'||Array.isArray(obj))throw 0;return obj;}
 catch{fail(name+' is not a result JSON object.');}
}
function discover(files){return buildMenu(resultGroups(files));}

async function discoverWithBatches(files){
 const groups=resultGroups(files),batches=[],claimed=new Set();
 for(const [dir,g] of groups){
  const manifestFile=g.get('neb-batch.json');
  if(!manifestFile)continue;
  const m=await json(manifestFile,'neb-batch.json');
  if(m.schema!=='simsforge.neb-batch-results.v1'||!Array.isArray(m.paths)||!m.paths.length||m.paths.length>200)
   fail('Invalid NEB batch manifest: expected 1–200 paths and a supported schema.');
  const paths=[],ids=new Set();
  for(const [i,p] of m.paths.entries()){
   if(!p||typeof p.id!=='string'||!p.id.trim()||ids.has(p.id)
    ||typeof p.directory!=='string'||!p.directory.split('/').every(k=>/^[a-z0-9_-][a-z0-9_.-]*$/i.test(k))
    ||!['pending','completed','failed','running'].includes(p.status))
    fail('Invalid entry '+(i+1)+' in NEB batch manifest.');
   const child=dir+p.directory+'/';
   if(claimed.has(child))fail('Duplicate path directory in NEB batch manifest.');
   ids.add(p.id);claimed.add(child);
   paths.push({kind:'neb',id:p.id,label:typeof p.label==='string'&&p.label.trim()?p.label:p.id,
    folder:child.slice(0,-1),status:p.status,returnCode:Number.isInteger(p.returnCode)?p.returnCode:null,error:typeof p.error==='string'?p.error.slice(0,400):null,g:groups.get(child)||new Map()});
  }
  const folder=dir?dir.slice(0,-1):'Selected files';
  batches.push({kind:'neb-batch',folder,title:folder+' · NEB batch',paths});
 }
 return [...batches,...buildMenu(groups,claimed)];
}

async function readBatchPath(path){
 if(path.status==='pending'||path.status==='running')
  return {path,status:path.status,result:null,message:path.status==='pending'?'Not run yet.':'Still running when this manifest was saved.'};
 if(!path.g.has('neb_profile.csv'))
  return {path,status:path.status==='failed'?'failed':'missing',result:null,message:path.status==='failed'?
   ('The job failed'+(path.returnCode===null?'':` (exit ${path.returnCode})`)+'. No profile was available.'+(path.error?' '+path.error:'')):
   'No profile was imported. Select the whole results folder to include the path subfolders.'};
 try{
  // A failed execution cannot supply an accepted barrier, even if stale files are still present.
  const failed=path.status==='failed';
  const result=failed?neb(await fileText(path.g.get('neb_profile.csv'),'neb_profile.csv')):await read(path);
  if(result.path!=null&&result.path!==path.id)
   fail('The NEB summary path ID does not match the batch manifest.');
  return {path,result,status:failed?'failed':result.confirmed?'converged':'candidate',
   message:failed?'The job failed. Its profile is shown for diagnosis only.':null};
 }catch(e){
  return {path,status:path.status==='failed'?'failed':'invalid',result:null,message:e.message};
 }
}
async function read(dataset){
 const f=dataset.g;
 if(dataset.kind==='calibration')return calibration(await json(f.get('calibration.json'),'calibration.json'));
 if(dataset.kind==='neb')return neb(await fileText(f.get('neb_profile.csv'),'neb_profile.csv'),await json(f.get('neb_summary.json'),'neb_summary.json'));
 if(dataset.kind==='sampled')return mc(await fileText(f.get('swap-thermo.csv'),'swap-thermo.csv'),null,true);
 const meta=await json(f.get('summary.json'),'summary.json'), history=f.get('history.csv');
 if(history){
  const raw=await fileText(history,'history.csv',128*1024*1024),r=root.SFScientificHistory.parse(raw,meta);
  const sgc=!!r.families.sgc,gc=!!r.families.gcmc,canonical=!!r.families.canonical;
  const symbol='U'+(sgc?' − ΣᵢΔμᵢNᵢ':'')+(gc?' − μₓNₓ':'');
  const composition=sgc?{activeCount:meta.active_atom_count,reference:meta.reference_type,species:meta.active_types.map(t=>({type:t,label:speciesName(meta.element_by_type,t),deltaMu:meta.delta_mu_eV[t],initial:r.countAt(t,0),changes:r.changes[t].map(([x,count])=>({x,count}))}))}:null;
  // Limit plot object count without changing the exact history or choosing
  // artificial averaged compositions. Keep the extrema in each display bin.
  const points=[],stride=Math.max(1,Math.ceil(r.n/10000));
  for(let i=0;i<=r.n;i+=stride){
   let low=i,high=i,end=Math.min(r.n,i+stride-1);
   for(let j=i+1;j<=end;j++){if(r.potential[j]<r.potential[low])low=j;if(r.potential[j]>r.potential[high])high=j;}
   for(const j of [...new Set([i,low,high,end])].sort((a,b)=>a-b))points.push({x:j,y:r.potential[j]});
  }
  return {type:'mc',label:[...(canonical?['Canonical']:[]),...(sgc?['SGC']:[]),...(gc?['GC']:[])].join(' / ')+' Monte Carlo',symbol,yLabel:'Ensemble potential '+symbol+' (eV)',points,attempts:r.n,accepted:r.accepted[r.n],excluded:r.excluded,confirmed:r.verified,exactHistory:r,logged:r.n,stage:meta.id,temperature:meta.temperature_K,gcSampling:meta.gc_sampling,gcReference:meta.reservoir_reference,composition,occupancy:r.occupancy,interstitial:speciesName(meta.element_by_type,meta.interstitial_type),
   ...(sgc&&gc?{kernels:{sgc:r.families.sgc.attempts[r.n],gc:r.families.gcmc.attempts[r.n],trans:r.families.sgc.accepted[r.n],insert:r.insert,del:r.del}}:{}),
   statusSummary:r.verified?'Scientific state history agrees with the completed stage summary.':'Partial stage history.',
   note:'Exact accepted-state energies, decisions and composition or occupancy transitions. Raw trial energies, proposal atom IDs and random variates are not retained in Scientific mode.'};
 }
 const raw=await fileText(f.get('moves.csv'),'moves.csv');
 const r=meta?.kind==='hybrid_sgc_gcmc'||raw.slice(0,1000).split(/\r?\n/,1)[0].split(',').includes('move_family')?hybrid(raw,meta):mc(raw,meta);
 return {...r,csroSummary:meta,gcSampling:meta.gc_sampling,gcReference:meta.reservoir_reference};
}
const api={mc,hybrid,compositionPoints,calibration,neb,discover,discoverWithBatches,readBatchPath,read};root.SFCustomResults=api;
if(typeof module!=='undefined')module.exports=api;
})(globalThis);
