/* Existing health tiles host the diagnostics; no global styling changes. */
(function(root){
'use strict';
const T=()=>root.SFReplicaView.tools;
const client=root.SFStatisticsClient??(typeof module!=='undefined'?require('./statistics-client.js'):null);
function history(q){
 const options=[{id:'energy',label:'Potential energy (eV)',value:i=>q.energy[i]}];
 if(q.potential&&q.families&&(q.families.sgc||q.families.gcmc))options.push({id:'potential',label:'Ensemble potential (eV)',value:i=>q.potential[i]});
 for(const t of q.summary?.active_types??[])if(q.compAt)options.push({id:'type_'+t,label:'Type '+t+' composition (at.%)',value:i=>q.compAt(t,i)});
 if(q.occupancy){let j=0;options.push({id:'occupancy',label:'Interstitial occupancy (atoms)',value:i=>{if(i<q.occupancy[j].x)j=0;while(j+1<q.occupancy.length&&q.occupancy[j+1].x<=i)j++;return q.occupancy[j].y;}});}
 return options;
}
// A sweep is a stated normalization, not an independent sample. Do not
// invent a denominator for variable-population or unknown legacy ensembles.
function sweepBasis(q){
 const s=q.summary;
 if(!s||q.occupancy||q.families?.gcmc)return null;
 if(['sgc_transmute','hybrid_c_sgc'].includes(s.kind)&&Number.isSafeInteger(s.active_atom_count)&&s.active_atom_count>0)return {count:s.active_atom_count,label:'active substitutional sites'};
 if(s.kind==='canonical_swap'&&Number.isSafeInteger(s.atom_count)&&s.atom_count>0){
  if(s.site_permissions?.oct?.length||s.site_permissions?.tet?.length||s.site_canonical&&!s.site_permissions)return null;
  const types=s.site_permissions?.host??s.swap_types,pop=s.type_populations_initial;
  if(Array.isArray(types)&&types.length>=2&&pop&&Object.values(pop).reduce((a,b)=>a+b,0)===s.atom_count){
   const count=types.reduce((a,t)=>a+(pop[t]??0),0);
   if(Number.isSafeInteger(count)&&count>0)return {count,label:'participating substitutional sites'};
  }
  return {count:s.atom_count,label:'fixed total atoms (nominal sweep)'};
 }
 return null;
}
function mc(into,rows,cache=client.createCache(),scope='mc'){
 if(!rows.length)return;
 const opts=history(rows[0].result);
 mount(into,opts.map(o=>[o.id,o.label]),(id,cut)=>rows.map(r=>{const q=r.result,o=history(q).find(x=>x.id===id),start=Math.floor(q.n*cut/100)+1;
  return {id:r.id,seed:q.summary?.seed,stage:q.summary?.id,first:start,stride:1,sweep:sweepBasis(q),values:Float64Array.from({length:q.n-start+1},(_,j)=>o.value(start+j))};}),{unit:'attempts',method:'mc',cache,scope});
 populationCovariance(into,rows,cache,scope);
}
function populationCovariance(into,rows,cache,scope){
 const first=rows[0].result,types=first.summary?.active_types??[],gc=!!first.occupancy;
 if(types.length+(gc?1:0)<2||types.length>16||!first.countAt&&types.length)return;
 const {make,heading,button,table,fmt}=T(),host=make('div',null,'ra-panel'),out=make('div');
 into.append(host);host.append(heading('Joint population fluctuations','Aligned post-attempt populations, including rejected and unavailable proposals. Sample covariance in atoms² is a descriptive fluctuation, not uncertainty of the mean or a certified susceptibility.'));
 const label=make('label','Discard initial (%)','ra-field'),cut=make('input');cut.type='number';cut.min=0;cut.max=90;cut.step=1;cut.value=50;label.append(cut);
 let active=null;const run=button('Calculate population covariance',async()=>{
  if(!cut.checkValidity()||cut.value==='')return;active?.cancel();out.replaceChildren();
  const discard=Number(cut.value),key=JSON.stringify([scope,'covariance',discard]);
  const names=[...types.map(t=>'Type '+t),...(gc?['Interstitial']:[])],size=rows.reduce((s,r)=>s+r.result.n-Math.floor(r.result.n*discard/100),0)*names.length;
  if(size>8000000){out.append(make('p','Population matrix exceeds memory budget. Choose a smaller retained interval.','ra-warning'));return;}
  run.disabled=cut.disabled=true;
  try{
   let d=cache.get(key);
   if(!d){
    const chains=rows.map(r=>{const q=r.result,start=Math.floor(q.n*discard/100)+1,n=q.n-start+1;let j=0;
     const arrays=types.map(t=>Float64Array.from({length:n},(_,i)=>q.countAt(t,start+i)));
     if(gc)arrays.push(Float64Array.from({length:n},(_,i)=>{const x=start+i;while(j+1<q.occupancy.length&&q.occupancy[j+1].x<=x)j++;return q.occupancy[j].y;}));return {id:r.id,arrays};});
    active=client.submit({covariance:chains},chains.flatMap(c=>c.arrays.map(a=>a.buffer)));d=await active.promise;cache.put(key,d);
   }
   if(!host.isConnected)return;
   for(const r of d.covariances)out.append(heading(r.id+' · '+r.n+' samples'),table(['Population',...names],r.matrix.map((v,i)=>[names[i],...v.map(x=>fmt(x,7))])));
   out.append(button('Export population covariance JSON',()=>T().save('population_covariance.json',JSON.stringify({schema:'simsforge.population-covariance.v1',discardPercent:discard,units:'atoms²',names,replicas:d.covariances},null,2),'application/json')));
  }catch(e){if(host.isConnected&&e.name!=='AbortError')out.append(make('p',e.message,'ra-warning'));}
  finally{active=null;run.disabled=cut.disabled=false;}
 });
 cut.onchange=()=>out.replaceChildren();host.append(label,run,out);
}
function mount(into,options,source,config){
 const {make,heading,select,button,table,fmt,lineChart}=T();
 const section=make('div',null,'ra-panel');into.append(section);
 section.append(heading('Correlated sampling & uncertainty','Observable-specific estimates from the original retained samples, never the display-decimated curve. Choose a defensible stationary interval; no diagnostic proves equilibrium.'));
 const controls=make('div',null,'ra-controls'),obs=select('Observable',options,options[0][0]),cutLabel=make('label','Discard initial (%)','ra-field'),cut=make('input');
 cut.type='number';cut.min=0;cut.max=90;cut.step=1;cut.value=config.cut??50;cutLabel.append(cut);
 const status=make('p','','ra-muted'),output=make('div'),cache=config.cache??client.createCache();let worker=null,token=0,report=null;
 const run=button('Calculate statistics',()=>calculate(false),true),advice=button('Suggest cutoff',()=>calculate(true)),cancel=button('Cancel',()=>reset());
 const reset=()=>{token++;worker?.cancel();worker=null;run.disabled=advice.disabled=false;cancel.hidden=true;report=null;output.replaceChildren();status.textContent='Calculate for the selected observable and interval.';};
 obs.s.onchange=cut.onchange=reset;controls.append(obs.l,cutLabel,run,advice,cancel);
 section.append(controls,status,output);reset();
 async function calculate(suggest){
  if(!cut.checkValidity()||cut.value==='')return;reset();let chains,gen=++token;
  const key=JSON.stringify([config.scope??'local',config.method,obs.s.value,suggest?'suggest':Number(cut.value)]);
  run.disabled=advice.disabled=true;cancel.hidden=false;status.textContent='Calculating from retained samples…';
  try{
   let cached=cache.get(key);
   if(!cached){
    chains=source(obs.s.value,suggest?0:Number(cut.value));if(!chains.length)throw Error('No eligible observations.');if(chains.reduce((n,c)=>n+c.values.length,0)>8000000)throw Error('Retained histories exceed memory budget. Increase discard or select one replica.');if(chains.some(c=>!(c.stride>0)))throw Error('Irregular or missing sample cadence; correlation estimates withheld.');
    const metadata=chains.map(({id,seed,stage,first,stride,sweep,values})=>({id,seed,stage,first,stride,sweep,n:values.length}));
    worker=client.submit({chains,method:config.method,suggest},chains.map(c=>c.values.buffer));
    const d=await worker.promise;cached={metadata,d};cache.put(key,cached);
   }
   if(gen!==token||!section.isConnected)return;
   const {metadata,d}=cached;
   if(suggest){status.textContent='Advisory only: maximizes estimated ESS over candidate suffixes (0–50% discard). Review traces and other observables before adopting.';
    output.append(table(['Replica','Suggested first sample ('+config.unit+')','Estimated ESS'],metadata.map((m,i)=>[m.id,d.suggestions[i]?fmt(m.first+d.suggestions[i].start*m.stride):'No reliable cutoff',fmt(d.suggestions[i]?.ess)])));return;}
   status.textContent='Estimates conditional on a stationary interval. Constant or short histories are flagged.';
   report={schema:'simsforge.correlated-statistics.v1',observable:obs.s.value,discardPercent:Number(cut.value),unit:config.unit,method:config.method,chains:metadata.map((m,i)=>{const {fullACF,...summary}=d.results[i];return {...m,...summary};}),agreement:d.agreement};
   if(report.chains.length>1&&d.agreement.value!==null&&d.agreement.value<=1.01&&report.chains.every(r=>r.status==='estimated')){const n=report.chains.length;report.replicaMean={mean:report.chains.reduce((s,r)=>s+r.mean,0)/n,mcse:Math.sqrt(report.chains.reduce((s,r)=>s+r.mcse**2,0))/n,weighting:'equal independent replica means; conditional on stationarity'};}
   output.append(table(['Replica','Samples','Mean','Sample SD','g','τint ('+config.unit+')','ESS','MCSE','Diagnostic'],report.chains.map(r=>[r.id,r.n,fmt(r.mean,8),fmt(r.sd),fmt(r.g),fmt(r.tau===null?null:r.tau*r.stride),fmt(r.ess),fmt(r.mcse,8),r.reason])));
   output.append(make('p','g = variance inflation factor; τint = g/2 × sample spacing; MCSE = correlated standard error of the mean. '+(config.method==='mc'?'Initial monotone positive sequence for reversible MC.':'Nonoverlapping batch means for stationary MD.')+' No confidence interval is certified.','ra-muted'));
   output.append(make('p','Replica agreement: '+(d.agreement.value===null?'Not established':fmt(d.agreement.value,5))+' · '+d.agreement.reason,'ra-muted'));
   if(report.replicaMean)output.append(make('p','Equal-weight replica mean: '+fmt(report.replicaMean.mean,8)+' ± '+fmt(report.replicaMean.mcse,8)+' MCSE (conditional on stationarity and independence).','ra-muted'));
   const curves=report.chains.map((r,i)=>({...r,rho:d.results[i].fullACF??r.acf})).filter(r=>r.rho.length);
   if(curves.length){report.acfExportNote='acf contains the first 256 lags for backwards compatibility; visualizations use the full available ACF at original cadence.';plotDiagnostics(output,curves,config);}
   output.append(button('Export statistics JSON',()=>T().save('correlated_'+obs.s.value+'_statistics.json',JSON.stringify(report,null,2),'application/json')));
  }catch(e){if(gen===token&&section.isConnected)status.textContent=e.name==='AbortError'?'Calculation cancelled.':e.message;}
  finally{if(gen===token){worker=null;run.disabled=advice.disabled=false;cancel.hidden=true;}}

 }
}

// The full ACF stays in memory as a typed array. SVGs use extrema-preserving
// display sampling only, with the real lag and the cutoff retained exactly.
function displayPoints(values,end,spacing=1,offset=0,marker=-1,scale=1){
 end=Math.min(end,values.length-1);if(end<0)return [];
 const stride=Math.max(1,Math.ceil((end+1)/750)),indices=new Set();
 for(let a=0;a<=end;a+=stride){
  const b=Math.min(a+stride-1,end);let lo=a,hi=a;
  for(let i=a+1;i<=b;i++){if(values[i]<values[lo])lo=i;if(values[i]>values[hi])hi=i;}
  for(const i of [a,lo,hi,b])indices.add(i);
 }
 if(Number.isInteger(marker)&&marker>=0&&marker<=end)indices.add(marker);
 return [...indices].sort((a,b)=>a-b).map(i=>({x:(offset+i*spacing)*scale,y:values[i]}));
}
function lagLimits(curves,method){
 let maximum=0,automatic=0,minimum=Infinity;
 for(const r of curves){
  const n=r.rho.length-1,base=Math.max(256,Math.ceil(1.5*(r.cutoff??0)),Math.ceil(2*(r.g??0)));
  maximum=Math.max(maximum,n*r.stride);automatic=Math.max(automatic,Math.min(n,base)*r.stride);minimum=Math.min(minimum,r.stride);
 }
 return {maximum,automatic,minimum:Math.min(minimum,maximum)};
}
function sweepScale(curves){
 const first=curves[0]?.sweep;
 return first&&Number.isSafeInteger(first.count)&&first.count>0&&curves.every(r=>r.sweep?.count===first.count&&r.sweep?.label===first.label)?first:null;
}
function cumulative(r,method,limit,scale=1){
 const last=Math.min(r.rho.length-1,Math.floor(limit/r.stride+1e-9));
 if(method==='mc'){
  // Exactly the paired, monotone positive sequence used by the MC estimator.
  // No continuation after truncation and no fabricated plateau.
  if(!Number.isFinite(r.g)||!Number.isInteger(r.cutoff)||r.cutoff<1)return [];
  const n=Math.floor((Math.min(last,r.cutoff)+1)/2),values=new Float64Array(n);
  let prev=Infinity,total=0;
  for(let j=0;j<n;j++){const i=2*j,p=Math.min(prev,r.rho[i]+r.rho[i+1]);if(!(p>0))throw Error('Inconsistent MC estimator window.');total+=p;prev=p;values[j]=2*total-1;}
  return [{x:0,y:1},...displayPoints(values,n-1,2,1,n-1,r.stride*scale)];
 }
 // MD's actual g is from batch means, not this exploratory ACF sum.
 let sum=1;const values=new Float64Array(last+1);values[0]=1;
 for(let j=1;j<=last;j++){sum+=2*r.rho[j];values[j]=sum;}
 return displayPoints(values,last,1,0,-1,r.stride*scale);
}
function plotDiagnostics(into,curves,config){
 const {make,button,select,lineChart,fmt,palette}=T(),limits=lagLimits(curves,config.method),sweep=config.unit==='attempts'?sweepScale(curves):null;
 const host=make('div'),controls=make('div',null,'ra-controls'),charts=make('div',null,'ra-charts'),detail=make('p','','ra-muted');
 const unit=sweep?select('Lag units',[['attempts','Attempts'],['sweeps','Sweeps']],'attempts'):null;
 const label=make('label','Maximum lag','ra-field'),lag=make('input');lag.type='number';lag.step='any';label.append(lag);
 let native=limits.automatic,scale=1;
 const set=()=>{lag.min=String(limits.minimum*scale);lag.max=String(limits.maximum*scale);lag.value=String(native*scale);};
 const auto=button('Auto range',()=>{native=limits.automatic;set();draw();});
 const full=button('Full range',()=>{native=limits.maximum;set();draw();});
 const apply=()=>{if(lag.value===''||!lag.checkValidity())return;native=Math.min(limits.maximum,Math.max(limits.minimum,Number(lag.value)/scale));set();draw();};
 lag.onchange=apply;lag.addEventListener('keydown',e=>{if(e.key==='Enter')apply();});
 if(unit){unit.s.onchange=()=>{scale=unit.s.value==='sweeps'?1/sweep.count:1;set();draw();};controls.append(unit.l);}
 controls.append(label,auto,full);host.append(controls,detail,charts);into.append(host);set();draw();
 function draw(){
  const method=config.method,displayUnit=unit?.s.value??config.unit,xLabel='Lag ('+displayUnit+')',common={xLabel,xInteger:displayUnit==='attempts',xRange:[0,native*scale],replicaLegend:true,zero:true};
  const all=curves.map((r,i)=>({...r,color:curves.length===1?'#267d83':palette[i%palette.length]}));
  const references=all.filter(r=>Number.isFinite(r.g)&&r.cutoff>0&&r.cutoff*r.stride<=native).map(r=>({label:r.id,x:r.cutoff*r.stride*scale,kind:method==='mc'?'MC truncation':'MD batch length (not ACF cutoff)'}));
  const acf=all.map(r=>({label:r.id,color:r.color,points:displayPoints(r.rho,Math.floor(native/r.stride+1e-9),1,0,Number.isFinite(r.g)?r.cutoff:-1,r.stride*scale)}));
  const running=all.map(r=>({label:r.id,color:r.color,points:cumulative(r,method,native,scale)})).filter(r=>r.points.length);
  const warning=all.some(r=>r.rho.length<r.n)?' Only a partial ACF is available; reload the analyzer for the full range.':'';
  const markers=all.filter(r=>Number.isFinite(r.g)&&r.cutoff>0).map(r=>r.id+' '+fmt(r.cutoff*r.stride*scale,8)).join(' · ');
  detail.textContent='Displayed through '+fmt(native*scale,9)+' '+displayUnit+' of '+fmt(limits.maximum*scale,9)+' available. '+(sweep?'One sweep = '+sweep.count+' attempted moves ('+sweep.label+'). ':'')+(markers?(method==='mc'?'MC truncation: ':'MD batch length: ')+markers+'. ':'')+warning;
  charts.replaceChildren(lineChart('Autocorrelation','ρ',acf,[],{...common,referenceX:references,exportName:'correlated_acf',note:'Original-cadence ACF; display preserves bin extrema. Dashed markers identify '+(method==='mc'?'the last included lag of the MC estimator.':'the MD batch length, not an ACF truncation.')+' Large-lag estimates are noisy.'}));
  if(running.length)charts.append(lineChart(method==='mc'?'Cumulative statistical inefficiency':'Cumulative ACF sum (exploratory)','g',running,[],{...common,referenceX:method==='mc'?references:[],exportName:'correlated_cumulative_g',note:method==='mc'?'Running initial monotone positive sequence; each curve ends at its own truncation, where it equals the reported g. Lag zero is shown as the uncorrelated baseline g = 1.':'Raw 1 + 2Σρ through each lag; this noisy diagnostic is NOT the MD batch-means estimate reported above.'}));
 }
}
// CSRO recorder emits a scalar series at fixed sweep cadence, at job result root.
function parseCSRO(text,objective,q){
 const lines=text.trimEnd().split(/\r?\n/),header=lines.shift();
 if(header!=='attempt,sweep,alpha,central_count,neighbor_fraction')throw Error('Unexpected CSRO header.');
 const n=q.summary.atom_count,pair=objective.pair,burn=objective.burnInSweeps,every=objective.sampleEveryAttempts??objective.sampleEverySweeps*n;
 if(!Number.isSafeInteger(n)||n<2||!Array.isArray(pair)||pair.length!==2||pair[0]===pair[1]||!Number.isSafeInteger(burn)||burn<0||!Number.isSafeInteger(every)||every<1)throw Error('Invalid recording metadata.');
 const central=q.summary.type_populations_initial?.[pair[0]],fraction=q.summary.type_populations_initial?.[pair[1]]/n;
 if(!(central>0&&fraction>0&&fraction<1))throw Error('Invalid recorded species population.');
 const expected=Math.max(0,Math.floor((q.n-burn*n)/every));
 if(!expected||lines.length!==expected)throw Error('CSRO record length differs from planned attempts and cadence.');
 return lines.map((line,i)=>{
  const v=line.split(','),[attempt,sweep,alpha,count,xb]=v.map(Number);
  if(v.length!==5||v.some(x=>!x.trim())||!v.map(Number).every(Number.isFinite)||attempt!==burn*n+every*(i+1)||Math.abs(sweep-attempt/n)>1e-10*Math.max(1,sweep)||count!==central||Math.abs(xb-fraction)>1e-12||alpha>1+1e-12||alpha<1-1/fraction-1e-12)throw Error('CSRO observation differs from planned sampling or physical range.');
  return {x:attempt,y:alpha};
 });
}
async function csro(into,g,rows){
 const obj=g.ctx?.study?.objective;
 if(obj?.id!=='csro'||String(obj.stageId)!==String(g.stage)||!rows.length)return;
 const {make,heading,lineChart,button,save,csvCell}=T(),host=make('div',null,'ra-panel');into.append(host);
 host.append(heading('In-run CSRO','Warren–Cowley α; fixed periodic bulk lattice, recorded directly without saving intermediate structures.'));
 const good=[];
 for(const r of rows){
  const path=(r.dir??'').replace(/mc_\d+\/$/,'')+'csro.csv';
  // A shared root file is permissible only for a single nonreplicated job.
  const exact=r.source?.get('csro.csv')??g.indexed?.get(path)??(!g.replicated?g.indexed?.get(g.base+'csro.csv'):null);
  if(!exact){host.append(make('p',r.id+': scalar record not imported.','ra-muted'));continue;}
  try{if(exact.size>32*1024*1024)throw Error('Scalar file exceeds browser limit.');good.push({id:r.id,seed:r.result.summary.seed,stage:r.result.summary.id,points:parseCSRO(await exact.text(),obj,r.result),n:r.result.summary.atom_count});}
  catch(e){host.append(make('p',r.id+': '+e.message,'ra-warning'));}
 }
 if(!host.isConnected||!good.length)return;
 host.append(make('p','Pair types '+obj.pair.join(' → ')+' · shell '+obj.shell+' · every '+(obj.sampleEveryAttempts!=null?obj.sampleEveryAttempts+' attempt(s)':obj.sampleEverySweeps+' sweep(s)')+' · recorded after '+obj.burnInSweeps+' burn-in sweep(s).','ra-muted'));
 const display=p=>{const a=[],stride=Math.max(1,Math.ceil(p.length/1000));for(let i=0;i<p.length;i+=stride){const end=Math.min(i+stride-1,p.length-1);let lo=i,hi=i;for(let j=i+1;j<=end;j++){if(p[j].y<p[lo].y)lo=j;if(p[j].y>p[hi].y)hi=j;}for(const j of [...new Set([i,lo,hi,end])].sort((a,b)=>a-b))a.push(p[j]);}return a;};
 host.append(lineChart('Recorded chemical short-range order','α',good.map(r=>({label:r.id,points:display(r.points)})),[],{exportName:'recorded_csro',note:'Scalar post-attempt observations; no structures required. Display preserves bin extrema; CSV includes all recorded samples.'}));
 host.append(button('Export recorded CSRO CSV',()=>save('recorded_csro.csv',['replica,attempt,alpha',...good.flatMap(r=>r.points.map(p=>[r.id,p.x,p.y].map(csvCell).join(',')))].join('\n')+'\n')));

 const stride=obj.sampleEveryAttempts??good[0].n*obj.sampleEverySweeps;
 mount(host,[['csro','Warren–Cowley α']],(_,cut)=>good.map(r=>{const p=r.points.slice(Math.floor(r.points.length*cut/100));return {id:r.id,seed:r.seed,stage:r.stage,first:p[0]?.x,stride,sweep:{count:r.n,label:'fixed total atoms (nominal sweep)'},values:Float64Array.from(p,x=>x.y)};}),{unit:'attempts',method:'mc',cut:0});
}
// Fixed-geometry scalar records. Recompute alpha from auditable counts.
function parsePairCSRO(text,m,attempts){
 const lines=text.trimEnd().split(/\r?\n/),header=lines.shift();
 if(header!=='attempt,family,central_type,neighbor_type,central_count,neighbor_bonds,matching_bonds,reference_count,reference_population,alpha')throw Error('Unexpected pair-order header.');
 if(m.schema!=='simsforge.mc-pair-order.v1'||!Number.isSafeInteger(m.sample_every)||m.sample_every<1||!Number.isSafeInteger(m.host_count)||m.host_count<1||!Number.isSafeInteger(m.catalog_count)||m.catalog_count<0||!(m.cutoff_A>0)||!Array.isArray(m.pairs)||!m.pairs.length)throw Error('Invalid pair-order metadata.');
 const key=p=>p.join(':');
 const pairs=new Map(m.pairs.map(p=>[key(p),[]]));
 if(pairs.size!==m.pairs.length||m.pairs.some(p=>!Array.isArray(p)||p.length!==3||!['host-host','interstitial-host','interstitial-interstitial'].includes(p[0])||!p.slice(1).every(t=>Number.isSafeInteger(t)&&t>0)))throw Error('Invalid pair identities.');
 const expected=(Math.floor(attempts/m.sample_every)+1)*pairs.size;
 if(lines.length!==expected||m.rows!==expected)throw Error('Pair-order record length differs from cadence.');
 for(const line of lines){
  const v=line.split(','),[step,family,i,j,c,b,k,r,n,a]=v;
  const nums=[step,i,j,c,b,k,r,n].map(Number),[x,I,J,C,B,K,R,N]=nums;
  const arr=pairs.get(key([family,I,J]));
  const pop=family==='interstitial-interstitial'?m.catalog_count:m.host_count,centers=family==='host-host'?m.host_count:m.catalog_count;
  if(v.length!==10||v.slice(0,9).some(z=>!z.trim())||!nums.every(z=>Number.isSafeInteger(z)&&z>=0)||!arr||x!==arr.length*m.sample_every||C>centers||K>B||R>N||N!==pop||(!C&&B))throw Error('Invalid recorded pair counts or sampling cadence.');
  const y=B&&R&&N?1-(K/B)/(R/N):null;
  if(y===null?a!=='' : (!a.trim()||!Number.isFinite(Number(a))||Math.abs(Number(a)-y)>1e-10*Math.max(1,Math.abs(y))))throw Error('Recorded alpha disagrees with its underlying counts.');
  arr.push({x,y,counts:[C,B,K,R,N]});
 }
 return pairs;
}
const pairCache=new WeakMap();
async function pairCSRO(into,g,rows){
 const {make,heading,lineChart,button,save,csvCell}=T();
 into.append(heading('Recorded chemical short-range order','Fixed geometry · scalar observations of accepted MC states · no saved structures required.'));
 const good=[];
 for(const r of rows){
  const m=r.result.summary.csro_recording;
  if(m?.status!=='recorded'){into.append(make('p',r.id+': '+(m?.reason??'No in-run pair-order metadata. This run may predate the recorder; scalar values cannot be reconstructed without suitable structures.'),'ra-muted'));continue;}
  // Only use the same stage directory, never a sibling replica's record.
  // csro.csv is an accepted filename alias ONLY when its header and counts
  // validate against this stage's pair-order metadata.
  const names=[...new Set([m.file,'csro_pairs.csv','csro.csv'].filter(n=>['csro_pairs.csv','csro.csv'].includes(n)))];
  const f=names.map(n=>r.source?.get(n)??(r.dir!=null?g.indexed?.get(r.dir+n):null)).find(Boolean);
  if(!f){into.append(make('p',r.id+': recorder reports '+m.rows+' rows, but '+(m.file??'csro_pairs.csv')+' was not imported. Import the complete mc_'+r.result.summary.id+' stage folder, including its scalar CSV.','ra-warning'));continue;}
  try{
   if(f.size>32*1024*1024)throw Error('Scalar file exceeds browser limit.');
   let cached=pairCache.get(f);
   const identity=JSON.stringify([m,r.result.summary.attempts]);
   if(cached?.identity!==identity){cached={identity,pairs:parsePairCSRO(await f.text(),m,r.result.summary.attempts)};pairCache.set(f,cached);}
   good.push({id:r.id,m,pairs:cached.pairs});
  }catch(e){into.append(make('p',r.id+': '+e.message,'ra-warning'));}
 }
 if(!into.isConnected||!good.length)return;
 const scopes=[...new Set(good.map(r=>r.m.scope).filter(Boolean))];
 if(scopes.length)into.append(make('p',scopes.join(' · '),'ra-muted'));
 const groups=new Map();
 for(const r of good)for(const [key,points] of r.pairs){
  const [family,i,j]=key.split(':'),name=t=>r.m.element_by_type?.[t]??'Type '+t;
  const label=name(i)+' → '+name(j);
  const groupKey=JSON.stringify([family,label,r.m.parent,r.m.cutoff_A]);
  if(!groups.has(groupKey))groups.set(groupKey,{family,label,meta:r.m,series:[]});
  groups.get(groupKey).series.push({label:r.id,points});
 }
 const controls=make('div',null,'ra-controls'),choice=make('select'),chart=make('div'),field=make('label','Pair / reference geometry','ra-field');
 for(const [key,g] of groups){const o=make('option',g.label+' · '+g.family+' · '+g.meta.cutoff_A.toFixed(3)+' Å');o.value=key;choice.append(o);}
 field.append(choice);controls.append(field);into.append(controls,chart);
 into.append(make('p','α = 1 − P(neighbor | center)/reference fraction. Host neighbors use instantaneous host composition; interstitial neighbors use occupied / total candidate sites. Directed geometric bonds, not crystallographic shell assignments in defects. Negative α indicates enrichment of the selected neighbor. Undefined values (no eligible bonds or zero reference fraction) are not treated as zero.','ra-muted'));
 const display=points=>{const out=[],stride=Math.max(1,Math.ceil(points.length/1000));for(let i=0;i<points.length;i+=stride){const raw=points.slice(i,i+stride),b=raw.filter(p=>p.y!==null);if(!b.length){out.push(raw[0]);continue;}let lo=b[0],hi=lo;for(const p of b){if(p.y<lo.y)lo=p;if(p.y>hi.y)hi=p;}out.push(...[...new Set([b[0],lo,hi,b[b.length-1],raw.find(p=>p.y===null)].filter(Boolean))].sort((a,b)=>a.x-b.x));}return out;};
 function draw(){
  const g=groups.get(choice.value);if(!g)return;
  chart.replaceChildren(make('p','Cutoff '+g.meta.cutoff_A.toFixed(3)+' Å · '+g.meta.parent+' · '+g.series.length+' replica(s). Recorded cadence: '+[...new Set(good.filter(r=>g.series.some(s=>s.label===r.id)).map(r=>r.m.sample_every))].join(', ')+' attempts.','ra-muted'));
  const valid=g.series.map(r=>({label:r.label,points:display(r.points)})).filter(r=>r.points.some(p=>p.y!==null));
  if(valid.length)chart.append(lineChart(g.label,'α',valid,[],{zero:true,breakMissing:true,replicaLegend:true,exportName:'recorded_pair_csro',note:'Undefined samples omitted; CSV retains all observations and their raw counts.'}));
  else chart.append(make('p','All samples are undefined for this pair.','ra-muted'));
 }
 choice.onchange=draw;draw();
 into.append(button('Export recorded CSRO CSV',()=>save('recorded_pair_csro.csv',['replica,attempt,family,central_type,neighbor_type,central_count,neighbor_bonds,matching_bonds,reference_count,reference_population,alpha,cutoff_A',...good.flatMap(r=>[...r.pairs].flatMap(([key,pts])=>pts.map(p=>[r.id,p.x,...key.split(':'),...p.counts,p.y??'',r.m.cutoff_A].map(csvCell).join(','))))].join('\n')+'\n')));
}
root.SFStatisticsView={mc,mount,history,csro,parseCSRO,pairCSRO,parsePairCSRO,sweepBasis,sweepScale,lagLimits,displayPoints,cumulative};
})(globalThis);



