/* Replica- and condition-aware SGC dashboards. */
(()=>{
'use strict';
const S=window.SFSGCResults,T=window.SFReplicaView.tools;
const {make,fmt,plus,button,table,heading,metric,lineChart,tile,select,zipFiles,csroPanel,captureExports,csvCell}=T;
const colors=['#176e75','#a86c4e','#74659a','#728954','#b68b3c','#487b9e','#aa6b89'];
const sessions=new WeakMap();
const stats=S.stats, pct=v=>fmt(v*100,6)+'%', mapText=(m,labels={},ref)=>Object.entries(m??{}).filter(([t])=>String(t)!==String(ref)).map(([t,v])=>(labels[t]??'Type '+t)+': '+fmt(v,6)+' eV').join(' · ')||'—';
const targets=(m,labels={})=>Object.entries(m??{}).map(([t,v])=>(labels[t]??'Type '+t)+': '+pct(v)).join(' · ')||'—';
const csv=(fileMap,name,headers,rows)=>fileMap.set(name,new Blob([[headers,...rows].map(r=>r.map(csvCell).join(',')).join('\n')+'\n'],{type:'text/csv'}));
const put=(map,name,o)=>map.set(name,new Blob([JSON.stringify(o,null,2)+'\n'],{type:'application/json'}));
const statusText=s=>({verified:'Verified',partial:'Partial',missing:'Missing',invalid:'Invalid',failed:'Failed',converged:'Converged',budget_exhausted:'Budget exhausted',sampling_failed:'Sampling failed',insufficient_sampling:'Insufficient sampling',stalled:'Stalled'}[s]??s);
const failStatus=s=>['failed','invalid','sampling_failed'].includes(s);
function points(n,fn){
 const stride=Math.max(1,Math.ceil(n/850)),a=[];
 for(let i=0;i<=n;i+=stride){const end=Math.min(n,i+stride-1);let lo=i,hi=i;for(let x=i;x<=end;x++){const y=fn(x);if(Number.isFinite(y)){if(!Number.isFinite(fn(lo))||y<fn(lo))lo=x;if(!Number.isFinite(fn(hi))||y>fn(hi))hi=x;}}for(const x of [...new Set([i,lo,hi,end])].sort((a,b)=>a-b)){const y=fn(x);if(Number.isFinite(y))a.push({x,y});}}return a;
}
function overlay(rows,fn,title,unit,name,note,options={}){
 const n=Math.max(0,...rows.map(r=>r.result.n)),stride=Math.max(1,Math.ceil(n/850)),xs=[];
 for(let x=0;x<=n;x+=stride)xs.push(x);if(xs.at(-1)!==n)xs.push(n);
 const lines=rows.map(r=>({label:r.id,points:points(r.result.n,x=>fn(r.result,x))}));
 const mean=rows.length>1?xs.map(x=>({x,...stats(rows.map(r=>x<=r.result.n?fn(r.result,x):NaN))})).filter(p=>p.n):[];
 return lineChart(title,unit,lines,mean,{exportName:name,note,...options});
}
function knownPanel(d,into,context){
 const {rows,valid,s,system,c}=d,tag=c.id,failed=rows.some(r=>failStatus(r.status)||r.status==='Invalid'||r.status==='Incompatible'),complete=valid.length===rows.length;
 const diagnostics=S.conditionDiagnostics(d),rating=S.conditionHealth({status:complete?'verified':'partial',expected:rows.length,diagnostics,healthFailed:failed},'known');
 const health=tile('Simulation Statistics & Health',valid.length+' / '+rows.length+' verified · '+rating.text,'♥',rating.color);
 into.append(health.d);
 const h=health.body;
 if(!s){h.append(table(['Replica','Status','Note'],rows.map(r=>[r.id,r.status,r.note])));return;}
 const lab=t=>S.label(system,t),active=s.active_types,all=valid,agg=f=>stats(all.map(r=>f(r.result)));
 const metrics=make('div',null,'ra-metrics');
 metrics.append(metric('Temperature',fmt(s.temperature_K)+' K',s.kind==='hybrid_c_sgc'?'Canonical + SGC':'SGC transmutations'),
 metric('Late semi-grand potential',plus(agg(q=>q.late(x=>q.potential[x]/s.atom_count)))+' eV/atom','Final 50% of attempts; replica mean ± sample SD'),
 metric('SGC acceptance',plus(agg(q=>q.acceptance('sgc',q.n,q.n)))+' %','Accepted / attempted transmutations'),
 metric('Active sites',fmt(s.active_atom_count,12)+' / '+fmt(s.atom_count,12),'Composition normalized to active sites'));
 h.append(metrics,heading('Late-window diagnostic','Last three fifths: semi-grand potential block mean range ≤1 meV/atom and active composition range ≤1 percentage point. Last two fifths: nonzero SGC acceptance and change ≤2 percentage points. This is a heuristic, not proof of equilibrium.'),
 table(['Replica','Late Y range (meV/atom)','Largest composition range (pp)','SGC acceptance change (pp)','Diagnostic'],diagnostics.map(r=>[r.id,fmt(r.potentialRange*1000),fmt(r.compositionRange),fmt(r.acceptanceChange),r.pass?'Stationary':r.reason??'Uncertain'])),
 heading('Replica results','Only compatible, complete, independently seeded stages enter ensemble statistics.'),
 table(['Replica','Status','Seed','Attempts','SGC accepted (%)','Swap accepted (%)','Final Y (eV/atom)','MPI ranks','Wall time','Notes'],rows.map(r=>{const q=r.result;return [r.id,r.status,q?.summary.seed??'—',q?.n??'—',q?fmt(q.acceptance('sgc',q.n,q.n)):'—',q?.families.canonical?fmt(q.acceptance('canonical',q.n,q.n)):'—',q?fmt(q.potential[q.n]/s.atom_count,8):'—',q?.summary.mpi_ranks??'—',q?fmt(q.summary.wall_seconds)+' s':'—',r.note];})));
 window.SFStatisticsView.mc(h,valid,context.cache,tag);
 if(valid.length){
  const screen=make('div',null,'ra-panel'),out=make('div'),status=make('p','','ra-muted');
  h.append(screen);screen.append(heading('Production correlation screen','Final-half attempted states for each species; advisory for fixed Δμ sampling and retained as Knowledge Library evidence. Judge precision against your objective; the heart rating is independent. Unresolved diagnostics do not establish equilibrium.'));
  function show(ev){
   out.replaceChildren();
   if(ev?.diagnostics)out.append(table(['Species','Minimum chain ESS','Rank / folded R̂','Correlated MCSE (pp)','Sampling screen'],active.map(t=>{const v=ev.diagnostics[t];return [lab(t),fmt(v?.min_ess),fmt(v?.rhat),fmt(v?.correlated_standard_error==null?null:100*v.correlated_standard_error),v?.reliable?'Passed':'Unresolved (advisory)'];})));
   if(ev?.susceptibility_fraction_per_eV){const q=ev.susceptibility_fraction_per_eV;out.append(heading('Chemical susceptibility','Within-replica composition covariance × N/(kBT), relative to the reference species. Conditional fluctuation response; '+(q.sampling_screen_pass?'sampling screen passed.':'sampling unresolved; descriptive only.')),table(['Species',...q.types.map(lab)],q.matrix.map((v,i)=>[lab(q.types[i]),...v.map(x=>fmt(x,6))])));}
   status.textContent=ev?.diagnostics?'Production evidence calculated.':ev?.reason??'Production correlation not calculated; run when needed.';
   run.disabled=!!ev;
  }
  const run=button('Calculate production correlation',async()=>{
   if(run.disabled)return;run.disabled=true;status.textContent='Calculating production correlation…';
   try{
    const ev=await S.correlatedSummary(d);if(!context.alive())return;
    if(!ev)throw Error('Production correlation unavailable.');
    d.correlatedEvidence=ev;context.evidence.set(tag,ev);
    const K=window.SFKnowledge;if(K)context.saveKnown(K.known(d,context.summary));
    show(ev);
   }catch(e){if(context.alive()){run.disabled=false;status.textContent=e.name==='AbortError'?'Calculation cancelled.':e.message;}}
  });
  screen.append(run,status,out);show(context.evidence.get(tag));
 }

 if(d.initialization)h.append(heading('Target-centered initialization','Independent randomized labels on one relaxed cell. Late composition means must also agree within 1 percentage point across replicas for the stationarity screen.'),
 table(['Replica','Requested starting composition (at.%)','Actual starting composition (at.%)'],valid.map(r=>[r.id,fmt(100*r.result.summary.composition_initialization.fraction),fmt(r.result.compAt(d.initialization.solute_type,0))])));
 if(d.discovery){const q=d.discovery;h.append(heading('Discovery provenance',q.method==='dilute_energy_probe'?'Two-sided dilute estimates on fixed input geometry; not equilibrium chemical potentials.':'Compatible observed composition interpolation; not an equilibrium prediction.'),make('pre',JSON.stringify(q,null,2),'sgc-provenance'));}
 h.append(heading('Accepted move statistics','Late acceptance uses the final half of attempts. Accepted moves are not independent samples.'),table(['Replica','SGC attempts / active atom','Swap attempts / active atom','SGC accepted (total)','Swap accepted (total)','Late SGC (%)','Late swap (%)','Accepted moves / atom'],valid.map(r=>{const q=r.result,n=q.n,w=n-Math.floor(n/2),a=q.families.sgc.accepted[n],b=q.families.canonical?.accepted[n]??0;return [r.id,fmt(q.families.sgc.attempts[n]/s.active_atom_count,4),fmt((q.families.canonical?.attempts[n]??0)/s.active_atom_count,4),a,b,fmt(q.acceptance('sgc',n,w)),q.families.canonical?fmt(q.acceptance('canonical',n,w)):'—',fmt((a+b)/s.atom_count,6)];})));
 const thermo=tile('Thermodynamic histories','Semi-grand potential, internal potential energy and move acceptance','↗','#527f9b');into.append(thermo.d);
 const scope=select('Replica view',[['all','All verified replicas'],...rows.filter(r=>r.result).map(r=>[r.id,r.id+' · '+r.status])],'all');
 const win=make('input');win.type='number';win.min=1;win.max=Math.max(...rows.map(r=>r.result?.n??1));win.step=1;win.value=Math.max(1,Math.min(1000,Math.round(Number(win.max)*.01)));
 const wl=make('label','Rolling window (attempts)','ra-field');wl.append(win);const bar=make('div',null,'ra-controls');bar.append(scope.l,wl);
 const plots=make('div',null,'ra-charts'),popPlots=make('div',null,'ra-charts');
 thermo.body.append(bar,plots);
 const comp=tile('Composition & chemical potentials','Active substitutional composition, final and late-window statistics','◇','#527f9b');into.append(comp.d);
 comp.body.append(make('p','Reference: '+lab(s.reference_type)+' (Δμ = 0). '+mapText(s.delta_mu_eV,system.typeMap,s.reference_type)+'. Composition uses the '+s.active_atom_count+' active atoms, not spectators.'),table(['Species','Δμ (eV)','Initial (at.%)','Final (at.%)','Late mean (at.%) ± SD'],active.map(t=>[lab(t),fmt(s.delta_mu_eV[t]),plus(agg(q=>q.compAt(t,0))),plus(agg(q=>q.compAt(t,q.n))),plus(agg(q=>q.late(x=>q.compAt(t,x))))])),popPlots);
 function draw(){
  const r=scope.s.value==='all'?valid:rows.filter(x=>x.id===scope.s.value&&x.result),w=Math.max(1,Math.min(Number(win.max),Math.trunc(Number(win.value)||1)));win.value=w;
  plots.replaceChildren(overlay(r,(q,x)=>q.potential[x]/q.summary.atom_count,'Semi-grand potential Y = U − Σ ΔμᵢNᵢ','eV/atom',tag+'_semi_grand_potential','Accepted state after each attempted move. Chemical potentials are relative to the selected reference.',{yLabel:'Semi-grand potential Y (eV/atom)'}),
   overlay(r,(q,x)=>q.energy[x]/q.summary.atom_count,'Potential energy U','eV/atom',tag+'_potential_energy','Potential energy alone does not establish SGC convergence.'),
   overlay(r,(q,x)=>q.acceptance('sgc',x,w),'SGC transmutation acceptance','%',tag+'_sgc_acceptance','Trailing '+w+' total-attempt window; denominator includes SGC proposals only.',{bounded:[0,100]}));
  if(s.kind==='hybrid_c_sgc')plots.append(overlay(r,(q,x)=>q.acceptance('canonical',x,w),'Canonical swap acceptance','%',tag+'_canonical_acceptance','Trailing '+w+' total-attempt window; denominator includes canonical proposals, including unavailable swaps.',{bounded:[0,100]}));
  for(const family of Object.keys(s.kind==='hybrid_c_sgc'?{sgc:1,canonical:1}:{sgc:1}))plots.append(overlay(r,(q,x)=>q.families[family].accepted[x],family==='sgc'?'Cumulative accepted transmutations':'Cumulative accepted swaps','moves',tag+'_'+family+'_accepted','Accepted move count, not independent configurations.'));
  popPlots.replaceChildren(...active.map(t=>overlay(r,(q,x)=>q.compAt(t,x),lab(t)+' composition','at.%',tag+'_composition_type_'+t,'Active-site fraction. Bold mean and shaded sample SD only within this condition.')));
 }
 scope.s.onchange=draw;win.onchange=draw;draw();
 csroPanel({g:{base:d.base,stage:d.stage,indexed:d.index,replicated:rows.length>1,ctx:{study:d.study,meta:d.metadata}},system,rows:valid},valid,into);
 into.append(make('p','All late averages use the final half of each completed replica. They are descriptive, not a certified equilibrium average. Replica standard deviation is not a confidence interval.','ra-footnote'));
}
function calibrationPanel(set,d,into,alive){
 const {result:r,raw,c}=d,tag=c.id;
 const rating=S.conditionHealth(d,'calibrate'),health=tile('Simulation Statistics & Health',statusText(d.status)+(d.certified?' · '+rating.text:' · No certified Δμ'), '♥',rating.color);
 into.append(health.d);
 health.body.append(make('p',r?.correlated?'Correlation-aware calibration: each species must pass effective sample and replica agreement screens before a chemical-potential update or independent confirmation.':'Legacy calibration: original block-based result; correlation-aware confirmation is not established.','ra-muted'));
 if(!r){health.body.append(make('p',d.note??'No final calibration report available.','warn'));return;}
 const best=r.bestIndex==null?null:r.records[r.bestIndex],relax=raw.initial_relaxation,metrics=make('div',null,'ra-metrics');
 metrics.append(metric('Temperature',fmt(r.temperature)+' K','Fixed-volume calibration'),metric('Iterations',String(r.records.length),'Required confirmations: '+r.required),metric('Composition tolerance',pct(r.tolerance),'Guarded error includes uncertainty'),metric(d.certified?'Calibrated Δμ':'Best candidate (not calibrated)',best?mapText(raw.best_candidate?.delta_mu_eV,raw.element_by_type,raw.reference_type):'—',d.certified?'Independent confirmations passed':'Not certified for downstream simulations'));
 health.body.append(metrics,make('p',r.reason??(d.certified?'Calibration satisfied its sampling and confirmation criteria.':'Calibration did not meet the confirmation criteria.')),table(['Species','Target (at.%)','Achieved (at.%)','Uncertainty half-width (pp)','Δμ (eV)'],r.species.map((s,i)=>[s.label,pct(s.target),best?pct(best.mean[i]):'—',best?fmt(100*best.band[i]):'—',best?fmt(best.dm[i],8):'—'])));
 if(best&&raw.best_candidate?.sampling_diagnostics){const v=raw.best_candidate.sampling_diagnostics;health.body.append(heading('Correlated sampling evidence','Minimum per-chain ESS ≥ 50; rank-normalized folded split R̂ ≤ 1.01; diagnostic thresholds are not proof of equilibrium.'),table(['Species','Min ESS','R̂','MCSE (pp)','Screen'],r.species.map(s=>[s.label,fmt(v[s.type]?.min_ess),fmt(v[s.type]?.rhat),fmt(v[s.type]?.correlated_standard_error==null?null:100*v[s.type].correlated_standard_error),v[s.type]?.reliable?'Passed':'Unresolved'])));}
 const response=raw.best_candidate?.susceptibility_fraction_per_eV;if(response)health.body.append(heading('Chemical susceptibility (fraction/eV)','Within-replica covariance response; '+(response.sampling_screen_pass?'conditional on stationary sampling.':'sampling not established; descriptive only.')),table(['Species',...response.types.map(t=>raw.element_by_type?.[t]??t)],response.matrix.map((v,i)=>[raw.element_by_type?.[response.types[i]]??response.types[i],...v.map(x=>fmt(x,6))])));
 if(d.raw?.initial_guess)health.body.append(heading('Initial chemical-potential estimate',d.raw.initial_guess.method.replaceAll('_',' ')),make('pre',JSON.stringify({seed_eV:d.raw.initial_delta_mu_eV,...d.raw.initial_guess},null,2),'sgc-provenance'));
 if(relax)health.body.append(heading('Initial CG relaxation','The calibration uses the relaxed, fixed-volume structure.'),make('pre',JSON.stringify(relax,null,2),'sgc-provenance'));
 const conv=tile('Calibration convergence','Chemical potentials, measured composition and uncertainty','↗','#527f9b');into.append(conv.d);
 const sampled=r.records.filter(q=>q.status==='sampled'),charts=make('div',null,'ra-charts');
 for(const [i,sp] of r.species.entries()){
  if(!sp.reference)charts.append(lineChart(sp.label+' relative chemical potential','eV',[{label:sp.label,points:r.records.map(q=>({x:q.iteration,y:q.dm[i]}))}],[],{xLabel:'Calibration iteration',zero:true,exportName:tag+'_delta_mu_'+sp.type}));
  const groups=[{label:'Reported mean ± uncertainty',color:colors[i%colors.length],scatter:true,points:sampled.map(q=>({x:q.iteration,mean:100*q.mean[i],sd:100*q.band[i],n:2}))}];
  charts.append(lineChart(sp.label+' composition','at.%',[{label:'Target '+pct(sp.target),color:'#89949c',points:[{x:1,y:100*sp.target},{x:r.records.length,y:100*sp.target}]}],[],{groups,xLabel:'Calibration iteration',exportName:tag+'_target_'+sp.type,note:'Points: measured composition with the solver-reported uncertainty half-width (not replica SD).'}));
 }
 charts.append(lineChart('Worst guarded composition error','percentage points',[{label:'Tolerance',color:'#a86c4e',points:[{x:1,y:100*r.tolerance},{x:r.records.length,y:100*r.tolerance}]},{label:'Guarded error',color:'#176e75',points:sampled.map(q=>({x:q.iteration,y:100*q.score}))}],[],{xLabel:'Calibration iteration',exportName:tag+'_guarded_error',note:'Maximum over species of |measured − target| plus reported uncertainty. Must meet the tolerance and confirmation criteria.'}));
 conv.body.append(charts,table(['Iteration','Status','Guarded error (pp)','Qualified','Confirmations','Solver decision'],r.records.map((q,i)=>[q.iteration,q.status,fmt(q.score*100),q.qualified==null?'—':q.qualified?'Yes':'No',q.confirmations??'—',raw.records[i].decision??q.error??'—'])));
 const sam=tile('Composition sampling','Independent sampling chains at each trial chemical potential','◇','#527f9b');into.append(sam.d);
 const iteration=select('Iteration',r.records.map(q=>[q.iteration,'Iteration '+q.iteration+' · '+q.status]),best?.iteration??r.records.length),content=make('div');sam.body.append(iteration.l,content);
 let token=0;
 async function draw(){
  const seq=++token;content.replaceChildren(make('p','Reading sampling files…','ra-muted'));
  try{
   const data=await S.sampling(set,d,Number(iteration.s.value));if(!alive()||seq!==token)return;
   if(!data){content.replaceChildren(make('p','Sampling CSV or summary was not saved/imported for this iteration.','ra-muted'));return;}
   if(data.every(q=>q.points.length===0)){content.replaceChildren(make('p','Watchdog stopped all chains before production samples were recorded. No equilibrium inference is available.','ra-muted'));return;}
   const plots=make('div',null,'ra-charts');
   for(const [i,sp] of r.species.entries()){
    const lines=data.map(q=>({label:'Chain '+q.replica,points:q.points.map(p=>({x:p.x,y:100*p.values[i]}))})),xs=[...new Set(data.flatMap(q=>q.points.map(p=>p.x)))].sort((a,b)=>a-b),maps=lines.map(l=>new Map(l.points.map(p=>[p.x,p.y])));
    const mean=data.length>1?xs.map(x=>({x,...stats(maps.map(m=>m.get(x)))})):[];
    plots.append(lineChart(sp.label+' composition sampling','at.%',lines,mean,{xLabel:'Post-burn attempted moves',exportName:tag+'_iteration_'+iteration.s.value+'_type_'+sp.type,note:'Samples are aligned by post-burn attempt; spread is between independent sampling chains.'}));
   }
   content.replaceChildren(plots,table(['Chain','Seed','Samples','SGC acceptance (%)','Canonical acceptance (%)','Starting mixture'],data.map(q=>[q.replica,q.seed,q.samples,q.transmutation_attempts?fmt(100*q.accepted_transmutations_including_burn/q.transmutation_attempts):'—',q.canonical_attempts?fmt(100*q.accepted_swaps/q.canonical_attempts):'—',q.start])),make('p','Move-family acceptance is aggregated over burn-in plus production. The current calibration engine does not write potential-energy histories, per-attempt decisions or evolving atomic snapshots.','ra-footnote'));
   if(data.length&&data.every(q=>q.points.length>=2))window.SFStatisticsView.mount(content,r.species.map((sp,i)=>[i,sp.label+' composition (at.%)']),(key,cut)=>data.map(q=>{const p=q.points.slice(Math.floor(q.points.length*cut/100)),stride=p[1]?.x-p[0]?.x;if(p.some((v,i)=>i&&v.x-p[i-1].x!==stride))throw Error('Irregular sampling cadence.');return {id:'Chain '+q.replica,seed:q.seed,first:p[0].x,stride,sweep:Number.isSafeInteger(raw.active_atom_count)&&raw.active_atom_count>0?{count:raw.active_atom_count,label:'active substitutional sites'}:null,values:Float64Array.from(p,v=>100*v.values[Number(key)])};}),{unit:'attempts',method:'mc',cut:0});

  }catch(e){if(alive()&&seq===token)content.replaceChildren(make('p',e.message,'warn'));}
 }
 iteration.s.onchange=draw;draw();
}
function comparison(set,list,into){
 const mode=set.mode,labels=Object.assign({},...list.map(x=>x.labels??x.raw?.element_by_type??{})),overview=make('div',null,'ra-panel');
 overview.append(heading(mode==='known'?'Condition comparison':'Calibration map',mode==='known'?'Final-half composition means from independent replicas. Different temperatures and chemical potentials are never pooled.':'Only confirmed calibrations are included in the chemical-potential map. Unconverged candidates remain visible in their condition details.'));
 if(mode==='known'){
  overview.append(table(['Condition','Temperature (K)','Δμ relative to reference','Verified','Late active composition (at.% ± SD)','Late Y (eV/atom)'],list.map(q=>[q.id,fmt(q.temperature),mapText(q.mu,labels,q.reference),(q.verified??0)+' / '+(q.expected??0),Object.entries(q.composition??{}).map(([t,s])=>(labels[t]??'Type '+t)+' '+plus(s)).join(' · ')||'—',plus(q.potential??{n:0})])));
  const predictions=list.filter(q=>Number.isFinite(q.discovery?.target_fraction)&&q.discovery?.prediction);
  if(predictions.length){
   overview.append(heading('Prediction validation','Measured late-window composition minus the original predicted target. These are independent production results, not calibration confirmations. Every completed condition is stored for future guidance.'),
    table(['Condition','Temperature (K)','Species','Target (at.%)','Predicted Δμ (eV)','Measured (at.% ± SD)','Error (pp)','Evidence'],predictions.map(q=>{
     const d=q.discovery,t=d.active_types.find(t=>String(t)!==String(d.reference_type)),p=d.prediction,st=q.composition?.[t],target=100*d.target_fraction;
     return [q.id,fmt(q.temperature),labels[t]??'Type '+t,fmt(target,6),fmt(p.delta_mu_eV,8),st?plus(st):'—',Number.isFinite(st?.mean)?fmt(st.mean-target,5):'—',q.status==='verified'?(q.diagnostics?.length&&q.diagnostics.every(d=>d.pass)?'Stationarity screened':'Exploratory'):'Incomplete'];
    })));
  }
 }else overview.append(table(['Condition','Temperature (K)','Target composition','Status','Confirmed Δμ'],list.map(q=>[q.id,fmt(q.temperature),targets(q.target,labels),statusText(q.status),q.certified?mapText(q.raw.delta_mu_eV,labels,q.raw.reference_type):'—'])));
 const good=list.filter(q=>mode==='known'?q.verified>0:q.certified);
 // A binary isotherm can be represented by one chemical potential and one composition.
 // Multicomponent vectors stay in the table instead of collapsing unlike conditions onto a misleading scalar curve.
 const ref=mode==='known'?good[0]?.reference:good[0]?.raw?.reference_type;
 const types=mode==='known'?good[0]?.types:good[0]?.raw?.active_types;
 if(good.length&&types?.length===2&&good.every(q=>{const t=mode==='known'?q.types:q.raw.active_types;return t.length===2&&types.every(x=>t.includes(x))&&(mode==='known'?q.reference:q.raw.reference_type)===ref;})){
  const t=types.find(t=>t!==ref),temps=[...new Set(good.map(q=>q.temperature))].sort((a,b)=>a-b),groups=temps.map((temp,i)=>({label:fmt(temp)+' K',color:colors[i%colors.length],scatter:true,points:good.filter(q=>q.temperature===temp).map(q=>mode==='known'?{x:q.mu[t],...q.composition[t]}:{x:100*q.target[t],mean:q.raw.delta_mu_eV[t],sd:null,n:1}).sort((a,b)=>a.x-b.x)}));
  const chart=lineChart(mode==='known'?'Composition isotherms · '+(labels[t]??'Type '+t):'Calibrated Δμ · '+(labels[t]??'Type '+t),mode==='known'?'at.%':'eV',[],[],{groups,xLabel:mode==='known'?'Δμ relative to '+(labels[ref]??'type '+ref)+' (eV)':'Target composition (at.%)',yLabel:mode==='known'?(labels[t]??'Type '+t)+' composition (at.%)':'Δμ relative to '+(labels[ref]??'type '+ref)+' (eV)',exportName:'condition_comparison',note:mode==='known'?'Points: replica late-window means ± sample SD.':'Confirmed points only. No interpolation or uncertainty in Δμ is implied.'});
  const legend=make('div',null,'ra-legend');for(const g of groups){const k=make('span',g.label);k.style.borderLeft='4px solid '+g.color;k.style.paddingLeft='7px';legend.append(k);}overview.append(legend,chart);
 }
 into.append(overview);
}
async function exportData(set,list,active,container,progress,alive,evidence){
 const files=new Map(),charts=new Map();
 captureExports(container,charts);
 const csro=container.querySelector('.ra-csro-output')?.analysisProvenance;if(csro)put(files,'csro_provenance.json',{condition:active,...csro});
 for(const [name,blob] of charts)files.set('plots/'+name,blob);
 if(set.manifest)put(files,'study_manifest.json',set.manifest);
 put(files,'condition_summary.json',list);
 const overviewRows=[];
 for(const [i,c] of set.conditions.entries()){
  if(!alive())throw Error('Analysis selection changed.');
  progress.textContent='Preparing condition '+(i+1)+' of '+set.conditions.length+'…';
  const d=await S.read(set,c),prefix='conditions/'+c.id+'/';
  put(files,prefix+'analysis.json',{...S.summarize(d),...(evidence.has(c.id)?{correlated_sampling:evidence.get(c.id)}:{})});
  // Include original input/output records needed to reproduce the analysis. Large atom snapshots remain in the original results folder.
  for(const [p,f] of set.index){
   if(!p.startsWith(c.base))continue;
   const rel=p.slice(c.base.length);
   if(!rel||!/(?:^|\/)(?:condition|research-study|metadata|replica-status|replica-R\d+-status|execution|summary|calibration-status|calibration-config|calibration|bulk-provenance|sampling|discovery)\.json$|(?:^|\/)(?:moves|occupancy|species_audit|transition_audit)\.csv$|(?:^|\/)iteration-trace\.jsonl$/.test(rel))continue;
   if(set.conditions.length===1&&set.stage&&set.mode==='known'&&/mc_\d+\//.test(rel)&&!rel.includes('mc_'+set.stage+'/'))continue;
   files.set(prefix+'source/'+rel,f);
  }
  if(d.mode==='known'&&d.rows){
   const types=d.s?.active_types??[],headers=['replica','attempt','U_eV_per_atom','Y_eV_per_atom',...types.map(t=>'type_'+t+'_active_at_pct'),'sgc_attempts','sgc_accepted','canonical_attempts','canonical_accepted','canonical_unavailable'];
   if(d.valid.length){
    const max=d.valid[0].result.n,w=Math.max(1,Math.min(1000,Math.round(max*.01))),families=Object.keys(d.valid[0].result.families),fields=[['U_eV_per_atom',(q,x)=>q.energy[x]/q.summary.atom_count],['Y_eV_per_atom',(q,x)=>q.potential[x]/q.summary.atom_count],...types.map(t=>['type_'+t+'_active_at_pct',(q,x)=>q.compAt(t,x)]),...families.map(k=>[k+'_window_acceptance_pct',(q,x)=>q.acceptance(k,x,w)])];
    const lines=[['attempt','acceptance_window_attempts',...fields.flatMap(([k])=>[k+'_mean',k+'_sample_sd',k+'_n'])].join(',')];
    for(let x=0;x<=max;x++)lines.push([x,w,...fields.flatMap(([,fn])=>{const v=stats(d.valid.map(r=>fn(r.result,x)));return [v.mean??'',v.sd??'',v.n];})].join(','));
    files.set(prefix+'ensemble_trajectory.csv',new Blob([lines.join('\n')+'\n'],{type:'text/csv'}));
   }
   for(const r of d.valid){
    const q=r.result,lines=[headers.join(',')];
    for(let x=0;x<=q.n;x++){const ca=q.families.canonical,sg=q.families.sgc;lines.push([r.id,x,q.energy[x]/q.summary.atom_count,q.potential[x]/q.summary.atom_count,...types.map(t=>q.compAt(t,x)),sg.attempts[x],sg.accepted[x],ca?.attempts[x]??0,ca?.accepted[x]??0,ca?.unavailable[x]??0].join(','));}
    files.set(prefix+r.id+'_trajectory.csv',new Blob([lines.join('\n')+'\n'],{type:'text/csv'}));
    for(const t of types)overviewRows.push([c.id,r.id,q.summary.temperature_K,t,q.summary.delta_mu_eV[t],q.late(x=>q.compAt(t,x)),q.compAt(t,q.n),q.late(x=>q.potential[x]/q.summary.atom_count),q.acceptance('sgc',q.n,q.n),q.summary.seed]);
   }
  }else if(d.result){
   const r=d.result;
   csv(files,prefix+'iterations.csv',['iteration','status','atom_type','target_fraction','delta_mu_eV','mean_fraction','uncertainty_half_width','guarded_error','qualified','confirmations'],r.records.flatMap(q=>r.species.map((s,i)=>[q.iteration,q.status,s.type,s.target,q.dm[i],q.mean?.[i],q.band?.[i],q.score,q.qualified,q.confirmations])));
   if(d.certified)for(const s of r.species)overviewRows.push([c.id,r.temperature,s.type,s.label,s.target,d.raw.best_candidate.mean_fractions[s.type],d.raw.delta_mu_eV[s.type],d.raw.best_candidate.iteration]);
  }
 }
 csv(files,set.mode==='known'?'replica_late_statistics.csv':'calibrated_chemical_potentials.csv',set.mode==='known'?['condition','replica','temperature_K','atom_type','delta_mu_eV','late_mean_active_at_pct','final_active_at_pct','late_mean_Y_eV_per_atom','sgc_acceptance_pct','seed']:['condition','temperature_K','atom_type','species','target_fraction','achieved_fraction','calibrated_delta_mu_eV','confirmed_iteration'],overviewRows);
 if(set.manifest?.workflow?.schema==='simsforge.workflow.v1')put(files,'workflow.json',set.manifest.workflow);
 put(files,'analysis_manifest.json',{version:'0.19.8',mode:set.mode,study_intents:[...new Set(list.map(q=>q.study_intent).filter(Boolean))],selectedCondition:active,statistics:'Equal-weight independent replica averages; sample SD; final 50% of known Δμ attempts',chemicalPotential:'Y = U − Σ Δμᵢ Nᵢ; normalized by total atom count; composition normalized by active sites',calibration:'Only certified outputs in calibrated_chemical_potentials.csv; report uncertainty is not replica SD',figures:'Current dashboard figures and already-calculated CSRO only; original snapshots remain in the results folder.',files:[...files.keys(),'analysis_manifest.json']});
 const blob=await zipFiles(files),url=URL.createObjectURL(blob),a=make('a');a.href=url;a.download='simsForge_SGC_analysis.zip';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
}
async function render(set,into,alive){
 const shell=make('div',null,'ra-dashboard sgc-dashboard'),top=heading(set.mode==='known'?(set.manifest?.discovery_mode==='probe'?'Energy-probe Δμ sweep':set.manifest?.discovery_mode==='guided'?'Knowledge-guided Δμ sweep':'Fixed Δμ · SGC-MC'):'Adaptive Δμ calibration',set.conditions.length+' thermodynamic condition'+(set.conditions.length===1?'':'s')+' · '+(set.manifest?.exportId??'Imported results'));
 const progress=make('p','Checking condition results…','ra-muted'),cards=make('div',null,'sgc-conditions'),compare=make('div'),detail=make('div'),archive=make('div',null,'ra-panel');
 const workflow=set.manifest?.workflow;
 const isPreset=workflow?.schema==='simsforge.workflow.v1'&&workflow.id==='chemical_potential_mapping'&&workflow.exportId===set.manifest.exportId&&['discovery','targeted'].includes(workflow.phase);
 let continuation=null;
 if(isPreset){
  const panel=make('div',null,'ra-panel');
  panel.append(heading('Chemical potential mapping',workflow.phase==='discovery'?'Discovery phase · signed Δμ response':'Targeted phase · composition window'));
  continuation=make('p','Checking the exported phase.','ra-muted');
  panel.append(continuation);shell.append(top,panel,progress,cards,compare,detail,archive);
 }else shell.append(top,progress,cards,compare,detail,archive);
 into.append(shell);
 let session=sessions.get(set);if(!session){session={evidence:new Map(),cache:window.SFStatisticsClient.createCache(),saveKnown:window.SFKnowledge?.knownCapture()??(()=>{})};sessions.set(set,session);}
 const list=[],{evidence,cache,saveKnown}=session;let first=null;
 for(const [i,c] of set.conditions.entries()){
  const d=await S.read(set,c);if(!alive())return;
  const summary=S.summarize(d);summary.healthFailed=d.rows?.some(r=>failStatus(r.status)||r.status==='Invalid'||r.status==='Incompatible')??false;list.push(summary);if(i===0)first=d;
  const K=window.SFKnowledge;if(K){if(evidence.has(c.id))d.correlatedEvidence=evidence.get(c.id);if(d.mode==='calibrate')K.saveQuiet(K.calibration(d));else saveKnown(K.known(d,summary));}
  progress.textContent='Checked '+(i+1)+' / '+set.conditions.length+' conditions.';
 }
 if(!alive())return;
 const intents=[...new Set(list.map(q=>q.study_intent).filter(Boolean))];if(intents.length===1)top.querySelector('h3').textContent=S.intentLabel(intents[0]);
 const ok=list.filter(q=>set.mode==='known'?q.status==='verified':q.certified).length;
 progress.textContent=ok+' / '+list.length+(set.mode==='known'?' conditions fully verified':' calibrations confirmed')+'.';
 if(continuation)continuation.textContent=workflow.phase==='discovery'?(ok===list.length?'Discovery execution verified. Review stationarity and the measured composition range before using Explore a composition window in Simulation Designer. Compatible observations can guide, but do not certify, the next sweep.':'Discovery incomplete or failed. Review available conditions before attempting targeted exploration.'): 'Compare the achieved compositions against their targets. Predictions are exploratory; execution verification alone does not establish equilibrium.';
 if(set.conditions.length>1)comparison(set,list,compare);
 let seq=0,active=null;const opts=[];
 async function choose(i,d=null){
  const ticket=++seq;active=set.conditions[i].id;opts.forEach((b,j)=>b.setAttribute('aria-pressed',String(j===i)));window.SFReplicaView.clear();
  detail.replaceChildren(make('p','Reading '+active+'…','ra-muted'));
  const value=d??await S.read(set,set.conditions[i]);if(!alive()||ticket!==seq)return;value.correlatedEvidence=evidence.get(set.conditions[i].id)??null;
  detail.replaceChildren(heading(active+' · '+fmt(value.c.temperature_K??value.s?.temperature_K??value.raw?.temperature_K)+' K',set.mode==='known'?mapText(value.s?.delta_mu_eV??value.c.delta_mu_eV,value.system?.typeMap,value.s?.reference_type):targets(value.c.target_fractions,value.raw?.element_by_type)));
  if(value.mode==='known'&&value.rows)knownPanel(value,detail,{cache,evidence,saveKnown,summary:list[i],alive:()=>alive()&&ticket===seq});
  else if(value.mode==='calibrate')calibrationPanel(set,value,detail,()=>alive()&&ticket===seq);
  else detail.append(make('p',value.note??'No verified data available.','warn'));
 }
 list.forEach((q,i)=>{
  const b=make('button',null,'sgc-condition');b.type='button';b.setAttribute('aria-pressed','false');const label=make('span',q.id+' · '+fmt(q.temperature)+' K','sgc-condition-title'),summary=make('small',set.mode==='known'?mapText(q.mu,q.labels,q.reference):targets(q.target,q.raw?.element_by_type)),state=make('span',(set.mode==='known'&&q.verified!=null?q.verified+'/'+q.expected+' · ':'')+statusText(q.status),'sgc-state '+(failStatus(q.status)?'bad':(q.status==='verified'||q.certified)?'good':'pending'));
  const rating=S.conditionHealth(q,set.mode),healthText=rating.text;
  const heart=document.createElementNS('http://www.w3.org/2000/svg','svg');heart.setAttribute('viewBox','0 0 24 24');heart.style.cssText='position:absolute;right:12px;top:10px;width:19px;height:19px;color:'+rating.color;const shape=document.createElementNS('http://www.w3.org/2000/svg','path');shape.setAttribute('d','M12 21C10.8 21 2 14.7 2 8.8C2 2.7 8.8 1.6 12 6.2C15.2 1.6 22 2.7 22 8.8C22 14.7 13.2 21 12 21Z');shape.setAttribute('fill','currentColor');heart.append(shape);const tip=document.createElementNS('http://www.w3.org/2000/svg','title');tip.textContent=healthText;heart.append(tip);heart.setAttribute('role','img');heart.setAttribute('aria-label',healthText);
  b.style.position='relative';label.style.paddingRight='24px';b.append(label,summary,state,heart);b.onclick=()=>choose(i);opts.push(b);cards.append(b);
 });
 const exportStatus=make('p','','ra-muted'),download=button('Download analysis ZIP',async()=>{download.disabled=true;try{await exportData(set,list,active,shell,exportStatus,alive,evidence);exportStatus.textContent='Archive prepared.';}catch(e){exportStatus.textContent='Export failed: '+e.message;}finally{download.disabled=false;}},true);
 archive.append(heading('Want it all?','Download analysis data for every condition, provenance, the current dashboard figures and any CSRO already calculated. The original atomic snapshots are not duplicated.'),download,exportStatus);
 await choose(0,first);
}
window.SFSGCView={render,overlay};
})();





