/* Interactive, device-local, binary composition prediction viewer. */
(function(root){
'use strict';
const K=root.SFKnowledge,A=root.SFPlotAxes,NS='http://www.w3.org/2000/svg';
const make=(tag,text,attrs={})=>{const el=document.createElement(tag);if(text!=null)el.textContent=text;for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);return el;};
const node=(tag,attrs={},text)=>{const el=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);if(text!=null)el.textContent=text;return el;};
const fmt=(x,n=4)=>Number.isFinite(x)?x.toFixed(n):'—';
const pct=x=>fmt(100*x,2);
function table(headers,rows){
 const w=make('div',null,{class:'iso-table'}),t=make('table'),head=make('thead'),h=make('tr');
 h.append(...headers.map(x=>make('th',x,{scope:'col'})));head.append(h);const body=make('tbody');
 for(const row of rows){const tr=make('tr');tr.append(...row.map(x=>make('td',x)));body.append(tr);}
 t.append(head,body);w.append(t);return w;
}
function chart(curve,predictions,solute,ref){
 const xa=A.axis(curve.points[0].mu,curve.points.at(-1).mu,{target:7}),ya=A.axis(0,100,{bounds:[0,100]}),xl='Δμ relative to '+ref+' (eV)',yl=solute+' composition (at.%)',g=A.layout(xa,ya,yl,xl),{W,H,px,py}=g;
 const svg=node('svg',{xmlns:NS,viewBox:'0 0 '+W+' '+H,role:'img','aria-label':'Measured and monotonic composition isotherm at '+curve.temperature_K+' K',class:'sf-scientific-plot',style:'min-width:400px'});
 A.axes(svg,xa,ya,g,{xLabel:xl,yLabel:yl});
 const fit=curve.fit.flatMap(b=>[[b.lower_eV,b.x],[b.upper_eV,b.x]]);
 if(curve.points.length>1)svg.append(node('polyline',{points:fit.map(([mu,x])=>px(mu)+','+py(100*x)).join(' '),fill:'none',stroke:'#176e75','stroke-width':2.5,'stroke-linejoin':'round'}));
 const palette=['#477991','#b48762','#879b82','#8c82aa','#a76d71','#718c9e','#a0a06f'];
 const campaignKeys=[...new Set(curve.raw.map(p=>p.campaign??p.geometry))].sort();
 for(const p of curve.raw){
  const cx=px(p.mu),color=palette[campaignKeys.indexOf(p.campaign??p.geometry)%palette.length];
  const provenance=' · '+(p.campaign?'Campaign '+p.campaign:'Record '+p.id.slice(0,10))+' · '+(p.source_level===1?'exploratory':'screened or confirmed');
  if(p.replica_points?.length){
   for(const r of p.replica_points){
    const dot=node('circle',{cx,cy:py(100*r.x),r:3.5,fill:color,opacity:.8,stroke:'#fff','stroke-width':.65});
    dot.append(node('title',{},p.mu.toPrecision(8)+' eV · '+pct(r.x)+' at.% · Replica '+r.id+' (seed '+r.seed+')'+provenance));svg.append(dot);
   }
  }
  if(!p.replica_points?.length||p.spread_kind==='correlated_mcse'){
   const cy=py(100*p.x);
   if(p.spread!=null){const a=py(100*Math.max(0,p.x-p.spread)),b=py(100*Math.min(1,p.x+p.spread));svg.append(node('line',{x1:cx,x2:cx,y1:a,y2:b,stroke:color,'stroke-width':1.5}));}
   const dot=node('circle',{cx,cy,r:4.5,fill:'#fff',stroke:color,'stroke-width':1.8});
   dot.append(node('title',{},p.mu.toPrecision(8)+' eV · '+pct(p.x)+' at.% (record mean)'+(p.spread!=null?' ± '+pct(p.spread)+' pp ('+p.spread_kind.replaceAll('_',' ')+')':'')+provenance));svg.append(dot);
  }
 }
 for(const p of predictions){const cx=px(p.delta_mu_eV),cy=py(100*p.target_fraction);const dot=node('path',{d:'M'+cx+' '+(cy-5)+'L'+(cx+5)+' '+cy+'L'+cx+' '+(cy+5)+'L'+(cx-5)+' '+cy+'Z',fill:'#b47844',stroke:'#fff','stroke-width':1});dot.append(node('title',{},pct(p.target_fraction)+' at.% → '+fmt(p.delta_mu_eV,6)+' eV (prediction)'));svg.append(dot);}
 const w=make('div',null,{class:'iso-chart'});w.append(svg);return w;
}
let selection='',low=5,high=30,count=6;
function render(records,host){
 host.replaceChildren();
 const groups=K.isothermGroups(records);
 if(!groups.length){host.append(make('p','No compatible binary SGC observations yet. Analyze or import results to build an isotherm.'));return;}
 const tools=make('div',null,{class:'library-tools'}),select=make('select',null,{'aria-label':'Isotherm selection'});
 const groupKey=g=>g.key;
 const label=g=>g.condition.active_types.map(t=>g.system.typeMap[t]).join('–')+' · '+g.condition.temperature_K+' K · '+g.identity.files.join(', ')+' · '+(g.system.parent??'Unspecified lattice')+' · '+g.system.atomCount+' atoms'+(Number.isFinite(g.system.latticeParameterA)?' · a = '+g.system.latticeParameterA+' Å':'');
 const labels=groups.map(label);
 for(const [i,g] of groups.entries())select.append(make('option',labels[i]+(labels.filter(v=>v===labels[i]).length>1?' · Variant '+(labels.slice(0,i+1).filter(v=>v===labels[i]).length):''),{value:groupKey(g)}));
 if(groups.some(g=>groupKey(g)===selection))select.value=selection;
 const selectionLabel=make('label','System, model and temperature ');selectionLabel.append(select);tools.append(selectionLabel);
 const input=(label,value,min,max,step)=>{const l=make('label',label+' '),n=make('input',null,{type:'number',min,max,step});n.value=value;l.append(n);tools.append(l);return n;};
 const lo=input('From (at.%)',low,0,100,'any'),hi=input('To (at.%)',high,0,100,'any'),n=input('Targets',count,2,100,1);
 const plot=make('div'),out=make('div');host.append(tools,plot,out);
 function draw(){
  selection=select.value;low=lo.valueAsNumber;high=hi.valueAsNumber;count=n.valueAsNumber;plot.replaceChildren();out.replaceChildren();
  const g=groups.find(g=>groupKey(g)===selection)??groups[0],ref=g.system.typeMap[g.condition.reference_type],solute=g.system.typeMap[g.condition.active_types.find(t=>t!==g.condition.reference_type)];
  try{
   const curve=K.displayIsotherm(g);
   const predictions=[];
   const replicas=curve.raw.reduce((n,p)=>n+(p.replica_points?.length??0),0),aggregates=curve.raw.filter(p=>!p.replica_points?.length).length;
   plot.append(make('p',curve.raw.length+' measured records · '+curve.points.length+' distinct Δμ values · '+replicas+' individual replica means · '+aggregates+' aggregate means'+(curve.campaign_count?' · '+curve.campaign_count+' identified campaigns':'')));
   if(curve.points.length<2)plot.append(make('p','A second distinct Δμ is required to calculate a fit.',{class:'iso-warning'}));
   if(curve.warnings.length){const p=make('p',curve.warnings.join(' '),{class:'iso-warning'});plot.append(p);}
   let error='';
   try{
    if(curve.points.length<2)throw Error('At least two distinct Δμ values are required for prediction.');
    if(!(low>=0&&low<high&&high<=100&&Number.isInteger(count)&&count>=2&&count<=100))throw Error('Choose a target range within 0–100 at.% and 2–100 points.');
    const list=Array.from({length:count},(_,i)=>K.predict(curve,(i===count-1?high:low+(high-low)*i/(count-1))/100));
    if(list.some((p,i)=>i&&p.delta_mu_eV<=list[i-1].delta_mu_eV))throw Error('Targets do not resolve distinct increasing chemical potentials.');
    predictions.push(...list);
   }catch(e){error=e.message;}
   plot.append(chart(curve,predictions,solute,ref),make('p','Marker color identifies the campaign (hover for source and evidence). Filled circles: individual late-half replica means. Open circles: aggregate means, with correlated MCSE when available; legacy aggregate-only records retain replica SD or calibration uncertainty. These error measures are not interchangeable. Teal: replica-weighted monotonic least-squares fit with linear interpolation. Amber diamonds: requested targets.',{class:'ra-footnote'}));
   if(error)out.append(make('p',error,{class:'iso-warning'}));
   if(predictions.length){
    out.append(make('h3',curve.mixed_geometries?'Exploratory chemical potential estimates':'Predicted chemical potentials'),make('p',(curve.mixed_geometries?'Combined-geometry estimates are for planning only; validate in a coherent bulk cell. ':'')+'Composition targets are evenly spaced. The observed bracket describes sampling resolution, not a confidence interval.',{class:'ra-footnote'}),
     table(['Target (at.%)','Δμ (eV)','Observed composition bracket (at.%)','Observed Δμ bracket (eV)','Evidence / resolution'],predictions.map(p=>[pct(p.target_fraction),fmt(p.delta_mu_eV,6),pct(p.lower_fraction)+'–'+pct(p.upper_fraction),fmt(p.lower_eV,6)+'–'+fmt(p.upper_eV,6),(p.confidence_level===1?'Exploratory':'Screened/confirmed source')+(p.composition_gap_at_percent>=10?' · sparse':'')]))); 
    const b=make('button',curve.mixed_geometries?'Copy exploratory Δμ list':'Copy predicted Δμ list',{class:'ra-button',type:'button'});b.onclick=async()=>{try{await navigator.clipboard.writeText(predictions.map(p=>p.delta_mu_eV.toPrecision(12)).join(', '));b.textContent='Copied Δμ list';}catch{b.textContent='Copy unavailable; use table values';}};out.append(b);
   }
   // Rank unresolved intervals by composition gap, restricted to the requested range when valid.
   const gaps=curve.fit.slice(1).map((b,i)=>{const a=curve.fit[i];return {a,b,gap:b.x-a.x,mu:(a.upper_eV+b.lower_eV)/2};}).filter(v=>v.gap>=.1&&(!Number.isFinite(low)||!Number.isFinite(high)||v.b.x>=low/100&&v.a.x<=high/100)).sort((a,b)=>b.gap-a.gap).slice(0,3);
   if(gaps.length)out.append(make('h3','Suggested refinement'),make('p','Midpoints of the largest unresolved composition intervals; run additional independent simulations and reanalyze to update the curve.'),table(['Observed bracket (at.%)','Suggested Δμ (eV)'],gaps.map(v=>[pct(v.a.x)+'–'+pct(v.b.x),fmt(v.mu,6)])));
   const checks=curve.raw.filter(p=>Number.isFinite(p.prediction_target));
   if(checks.length){
    out.append(make('h3','Prior prediction checks'),table(['Original target (at.%)','Measured (at.%)','Error (pp)','Δμ (eV)'],checks.map(p=>{const target=p.prediction_solute===String(curve.solute_type)?p.prediction_target:1-p.prediction_target;return [pct(target),pct(p.x),fmt(100*(p.x-target),2),fmt(p.mu,6)];})));
   }
  }catch(e){plot.append(make('p',e.message,{class:'iso-warning'}));}
 }
 select.onchange=draw;lo.oninput=hi.oninput=n.oninput=draw;draw();
}
root.SFIsothermView={render};
})(globalThis);
