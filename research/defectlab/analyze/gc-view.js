/* GC uses the same dashboard primitives and correlation controls as SGC. */
(function(root){
'use strict';
const G=root.SFGCResults,T=root.SFReplicaView.tools;
const {make,fmt,plus,button,table,heading,metric,tile,select,csroPanel,zipFiles,captureExports,csvCell}=T;
const stats=root.SFReplicaResults.stats,sessions=new WeakMap();
const familyName={canonical:'Canonical swap',sgc:'SGC transmutation',gcmc:'GC insertion/deletion'};
const occupancy=G.occupancy;
function panel(d,into,cache){
 const {rows,valid,s,system,c}=d;
 const diagnostics=valid.map(r=>({id:r.id,...G.diagnostics(r.result)})),failed=rows.some(r=>['Invalid','Incompatible','failed'].includes(r.status)),
 healthy=valid.length>0&&valid.length===rows.length&&diagnostics.every(x=>x.pass),rating=failed?'Execution or validation failure':healthy?'Late-window screen passed; equilibrium unproven':'Equilibration uncertain or incomplete';
 const h=tile('Simulation Statistics & Health',valid.length+' / '+rows.length+' verified · '+rating,'♥',failed?'#b84d48':healthy?'#478568':'#b58a38');into.append(h.d);
 h.body.append(heading('Replica results','Only complete, independently seeded, compatible replicas enter ensemble statistics.'),table(['Replica','Status','Seed','Attempts','MPI ranks','Wall time','Note'],rows.map(r=>[r.id,r.status,r.result?.summary.seed??'—',r.result?.n??'—',r.result?.summary.mpi_ranks??'—',r.result?fmt(r.result.summary.wall_seconds)+' s':'—',r.note])));
 if(!s||!valid.length)return;
 const lab=t=>system.typeMap[t]??'Type '+t,agg=f=>stats(valid.map(r=>f(r.result))),families=Object.keys(valid[0].result.families),active=s.active_types??[],N=s.host_atoms,M=s.initial_catalog_sites,sp=lab(s.interstitial_type);
 const summary=make('div',null,'ra-metrics');
 summary.append(metric('Temperature',fmt(s.temperature_K)+' K',G.label(s.kind)),
  metric('Chemical potential',fmt(s.mu_eV,8)+' eV',sp+' reservoir'),
  metric('Late occupancy',plus(agg(q=>q.late(x=>occupancy(q,x))))+' atoms','Final 50% of attempted states'),
  metric('GC acceptance',plus(agg(q=>q.acceptance('gcmc',q.n,q.n)))+' %','Accepted / attempted GC proposals'));
 h.body.append(summary,heading('Late-window diagnostic','Last three fifths: ensemble potential per fixed host atom range ≤1 meV, catalog occupancy and active composition ranges ≤1 percentage point. Last two fifths: nonzero GC acceptance and change ≤2 percentage points. Advisory stationarity heuristic, not proof of equilibrium.'),
 table(['Replica','Late potential range (meV/host atom)','Occupancy range (pp)','Composition range (pp)','GC acceptance change (pp)','Diagnostic'],diagnostics.map(x=>[x.id,fmt(x.energy==null?null:1000*x.energy),fmt(x.occ),fmt(x.comp),fmt(x.acceptanceChange),x.pass?'Stationary':x.reason??'Uncertain'])));
 if(s.gc_sampling==='relaxation-assisted')h.body.append(make('p','Relaxation-assisted sampling uses a path-dependent minimized-energy approximation; these diagnostics do not establish finite-temperature ensemble validity.','ra-warning'));
 h.body.append(heading('Accepted move statistics','Attempted moves are not independent samples.'),table(['Replica',...families.flatMap(k=>[familyName[k]+' attempts',familyName[k]+' accepted (%)']),'Insertions','Deletions','Hard exclusions'],valid.map(r=>{const q=r.result;return [r.id,...families.flatMap(k=>[q.families[k].attempts[q.n],fmt(q.acceptance(k,q.n,q.n))]),q.insert,q.del,q.excluded];})));
 root.SFStatisticsView.mc(h.body,valid,cache,c.id);
 h.body.append(button('Export GC trajectory CSV',()=>{
  const chunks=[['replica','attempt','potential_energy_eV','ensemble_potential_eV','interstitial_count','occupied_catalog_pct','interstitial_at_pct',...active.map(t=>'host_type_'+t+'_count')].join(',')+'\n'];
  for(const r of valid){const q=r.result;let j=0,part=[];
   for(let x=0;x<=q.n;x++){while(j+1<q.occupancy.length&&q.occupancy[j+1].x<=x)j++;const n=q.occupancy[j].y;
    part.push([r.id,x,q.energy[x],q.potential[x],n,100*n/M,100*n/(N+n),...active.map(t=>q.countAt(t,x))].map(csvCell).join(','));
    if(part.length===4096){chunks.push(part.join('\n')+'\n');part=[];}
   }
   if(part.length)chunks.push(part.join('\n')+'\n');
  }
  T.save(c.id+'_gc_trajectories.csv',chunks.join(''));
 }));
 const thermo=tile('Thermodynamic histories','Ensemble potential, potential energy, move acceptance','↗','#527f9b'),comp=tile('Composition & chemical potentials','Interstitial occupancy, site fraction and host composition','◇','#527f9b');
 into.append(thermo.d,comp.d);
 const scope=select('Replica view',[['all','All verified replicas'],...valid.map(r=>[r.id,r.id])],'all'),win=make('input');win.type='number';win.min=1;win.max=Math.max(...valid.map(r=>r.result.n));win.step=1;win.value=Math.max(1,Math.min(1000,Math.round(Number(win.max)*.01)));
 const wl=make('label','Rolling window (attempts)','ra-field');wl.append(win);const controls=make('div',null,'ra-controls'),plots=make('div',null,'ra-charts'),pop=make('div',null,'ra-charts');controls.append(scope.l,wl);thermo.body.append(controls,plots);
 comp.body.append(make('p',sp+' · μ = '+fmt(s.mu_eV,8)+' eV · '+N+' host atoms · '+M+' candidate sites. Catalog occupancy and overall atomic composition are distinct measures.'),
 table(['Observable','Initial','Final','Late mean ± replica SD'],[
 ['Interstitial population (atoms)',plus(agg(q=>occupancy(q,0))),plus(agg(q=>occupancy(q,q.n))),plus(agg(q=>q.late(x=>occupancy(q,x))))],
 ['Occupied catalog (%)',plus(agg(q=>100*occupancy(q,0)/M)),plus(agg(q=>100*occupancy(q,q.n)/M)),plus(agg(q=>q.late(x=>100*occupancy(q,x)/M)))],
 ['Interstitial composition (at.%)',plus(agg(q=>100*occupancy(q,0)/(N+occupancy(q,0)))),plus(agg(q=>100*occupancy(q,q.n)/(N+occupancy(q,q.n)))),plus(agg(q=>q.late(x=>100*occupancy(q,x)/(N+occupancy(q,x)))))],
 ...active.map(t=>[lab(t)+' active host composition (at.%)',plus(agg(q=>q.compAt(t,0))),plus(agg(q=>q.compAt(t,q.n))),plus(agg(q=>q.late(x=>q.compAt(t,x))))])]),pop);
 if(Array.isArray(s.surface_occupancy))comp.body.append(heading('Surface occupancy by site family','Final recorded site occupation for each face and geometric category.'),table(['Replica','Face','Category','Occupied / sites'],valid.flatMap(r=>(r.result.summary.surface_occupancy??[]).map(v=>[r.id,v.side,v.kind,v.occupied+' / '+v.sites]))));
 if(active.length)comp.body.append(table(['Host element','Relative Δμ (eV)'],active.map(t=>[lab(t),fmt(s.delta_mu_eV[t],8)])));
 if(s.reservoir_reference){const r=s.reservoir_reference;comp.body.append(heading('Bulk reservoir reference','Shared dilute bulk insertion reference; target bulk concentration is not the grain boundary occupancy.'),table(['Reference','E₀ (eV)','Target','μ (eV)'],[[r.reference_id??'—',fmt(r.E0_eV,8),fmt(r.concentration)+' '+r.unit,fmt(r.mu_eV,8)]]));}
 function draw(){
  const r=scope.s.value==='all'?valid:valid.filter(v=>v.id===scope.s.value),w=Math.max(1,Math.min(Number(win.max),Math.trunc(Number(win.value)||1)));win.value=w;
  const chart=(fn,title,unit,key,note,options={})=>root.SFSGCView.overlay(r,fn,title,unit,c.id+'_'+key,note,{replicaLegend:true,...options});
  const equation=active.length?'U − Σ ΔμᵢNᵢ − μₓNₓ':'U − μₓNₓ';
  plots.replaceChildren(chart((q,x)=>q.potential[x]/N,'Ensemble potential '+equation,'eV/host atom','ensemble','Normalized by the fixed host population, not the varying total atom count.'),
   chart((q,x)=>q.energy[x]/N,'Potential energy U','eV/host atom','energy','Accepted-state potential energy per fixed host atom.'));
  for(const k of families){plots.append(chart((q,x)=>q.acceptance(k,x,w),familyName[k]+' acceptance','%',k+'_acceptance','Trailing '+w+' attempted moves; denominator includes only this move family.',{bounded:[0,100]}),chart((q,x)=>q.families[k].accepted[x],familyName[k]+' cumulative accepted','moves',k+'_accepted','Accepted moves are not independent samples.'));}
  pop.replaceChildren(chart((q,x)=>occupancy(q,x),'Interstitial population','atoms','occupancy','Accepted-state occupancy, including rejections.'),
   chart((q,x)=>100*occupancy(q,x)/M,'Occupied catalog sites','%', 'site_fraction','Normalized by candidate sites.',{bounded:[0,100]}),
   chart((q,x)=>100*occupancy(q,x)/(N+occupancy(q,x)),sp+' atomic composition','at.%','atomic_fraction','Normalized by instantaneous total atom population.'),
   ...active.map(t=>chart((q,x)=>q.compAt(t,x),lab(t)+' host composition','at.%','host_'+t,'Normalized by active substitutional sites.')));
 }
 scope.s.onchange=draw;win.onchange=draw;draw();
 csroPanel({g:{base:d.base,stage:d.stage,indexed:d.index,replicated:rows.length>1,ctx:{study:d.study,meta:d.metadata}},system},valid,into);
 into.append(make('p','Late means are descriptive; replica SD is not confidence in the mean. The heart screen is independent of optional correlation diagnostics.','ra-footnote'));
}
async function render(set,into,alive){
 const shell=make('div',null,'ra-dashboard sgc-dashboard'),cards=make('div',null,'sgc-conditions'),detail=make('div'),compare=make('div'),archive=make('div',null,'ra-panel');
 shell.append(heading('Fixed-site grand canonical MC',set.conditions.length+' thermodynamic condition(s) · stage '+set.stage),cards,compare,detail,archive);into.append(shell);
 let session=sessions.get(set);if(!session){session={cache:root.SFStatisticsClient.createCache(),summaries:new Map()};sessions.set(set,session);}
 let ticket=0,active=null,current=null;const buttons=[];
 async function choose(c){
  const t=++ticket;active=c.id;current=null;root.SFReplicaView.clear();buttons.forEach((b,i)=>b.setAttribute('aria-pressed',String(set.conditions[i]===c)));
  detail.replaceChildren(make('p','Reading '+c.id+'…','ra-muted'));
  try{const d=await G.read(set,c);if(!alive()||t!==ticket)return;current=d;detail.replaceChildren(heading(c.id+' · '+(d.s?G.label(d.s.kind):'GC-MC'),d.s?fmt(d.s.temperature_K)+' K · μ = '+fmt(d.s.mu_eV,8)+' eV':'No completed replica'));panel(d,detail,session.cache);
   const b=buttons[set.conditions.indexOf(c)];b.querySelector('small').textContent=d.valid.length+'/'+d.rows.length+' verified · '+(d.s?fmt(d.s.mu_eV,8)+' eV':'—');
   const heart=b.querySelector('.gc-heart'),failed=d.rows.some(r=>['Invalid','Incompatible','failed'].includes(r.status)),healthy=d.valid.length>0&&d.valid.length===d.rows.length&&d.valid.every(r=>G.diagnostics(r.result).pass);
   heart.style.color=failed?'#b84d48':healthy?'#478568':'#b58a38';heart.title=failed?'Execution or validation failure':healthy?'Late-window screen passed; equilibrium unproven':'Equilibration uncertain or incomplete';
   for(const r of d.valid)if(r.result.summary.reservoir_reference&&root.SFKnowledge)root.SFKnowledge.saveQuiet(root.SFKnowledge.gcReference({confirmed:true,gcReference:r.result.summary.reservoir_reference,gcSampling:r.result.summary.gc_sampling},d.metadata,r.dir));
  }catch(e){if(alive()&&t===ticket)detail.replaceChildren(make('p',e.message,'ra-warning'));}
 }
 for(const c of set.conditions){const b=make('button',null,'sgc-condition');b.type='button';b.append(make('span',c.id+(c.temperature_K?' · '+fmt(c.temperature_K)+' K':''),'sgc-condition-title'),make('small',c.concentration!=null?fmt(c.concentration)+' '+c.unit:'Open condition'));const heart=make('span','♥','gc-heart');heart.style.cssText='position:absolute;right:12px;top:10px;color:#b58a38;font-size:19px';heart.title='Open condition to verify';b.style.position='relative';b.append(heart);b.onclick=()=>choose(c);cards.append(b);buttons.push(b);}
 if(set.conditions.length>1){const btn=button('Compare conditions',async()=>{btn.disabled=true;const items=[];try{for(const c of set.conditions){const d=await G.read(set,c);if(!alive())return;const q=d.s;items.push([c.id,fmt(q?.temperature_K??c.temperature_K),fmt(q?.mu_eV,8),d.valid.length+'/'+d.rows.length,q?plus(stats(d.valid.map(r=>r.result.late(x=>occupancy(r.result,x))))):'—']);}compare.replaceChildren(heading('Condition response','Late occupancy by condition; independent replica mean ± SD.'),table(['Condition','T (K)','μ (eV)','Verified','Late occupancy (atoms)'],items),btn);}finally{btn.disabled=false;}});compare.append(btn);}
 const status=make('p','','ra-muted'),download=button('Download analysis ZIP',async()=>{if(!current)return;download.disabled=true;try{const files=new Map();captureExports(detail,files);const d=current;files.set('metadata.json',new Blob([JSON.stringify({condition:active,system:d.system,replicas:d.rows.map(r=>({id:r.id,status:r.status,note:r.note,summary:r.result?.summary??null}))},null,2)],{type:'application/json'}));const blob=await zipFiles(files),url=URL.createObjectURL(blob),a=make('a');a.href=url;a.download='simsForge_gc_analysis.zip';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);status.textContent='Archive prepared.';}catch(e){status.textContent=e.message;}finally{download.disabled=false;}},true);
 archive.append(heading('Want it all?','Download the selected condition, current figures, and already opened CSRO data.'),download,status);
 await choose(set.conditions[0]);
}
root.SFGCView={render,panel};
})(globalThis);
