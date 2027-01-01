/* Replica-aware canonical MC dashboard. Separate from the simulation engine. */
(()=>{
'use strict';
const A=window.SFPlotAxes,R=window.SFReplicaResults,NS='http://www.w3.org/2000/svg';
const make=(tag,txt,cls)=>{const n=document.createElement(tag);if(txt!=null)n.textContent=txt;if(cls)n.className=cls;return n;};
const fmt=(x,d=5)=>Number.isFinite(x)?Number(x.toPrecision(d)).toLocaleString('en-US',{maximumSignificantDigits:d}):'—';
const plus=s=>s.n?fmt(s.mean,7)+(s.sd===null?'':' ± '+fmt(s.sd,3)):'—';
const csvCell=x=>x==null||typeof x==='number'&&!Number.isFinite(x)?'':String(x).replace(/"/g,'""').replace(/^(.*[,\r\n"].*)$/s,'"$1"');
let worker=null, generation=0,cache=new Map();
function clear(){window.SFStatisticsClient?.cancelAll();generation++;worker?.terminate();worker=null;cache=new Map();}
let archiveCapture=null,archiveErrors=[];
function save(name,txt,type='text/csv'){
 if(archiveCapture){archiveCapture.set(name,new Blob([txt],{type}));return;}
 const url=URL.createObjectURL(new Blob([txt],{type})),link=make('a');link.href=url;link.download=name;document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
}
function button(label,fn,primary=false){const b=make('button',label,primary?'ra-button primary':'ra-button');b.type='button';b.onclick=()=>{try{return fn();}catch(e){if(archiveCapture){archiveErrors.push(e.message);return;}throw e;}};return b;}
function csv(name,header,rows){save(name,[header,...rows].map(r=>r.map(csvCell).join(',')).join('\n')+'\n');}
function select(label,choices,v){
 const l=make('label',label,'ra-field'),s=make('select');for(const [value,text] of choices)s.add(new Option(text,String(value)));s.value=String(v);l.append(s);return {l,s};
}
function segmented(choices,value,onchange){
 const row=make('div',null,'ra-segment');row.setAttribute('role','group');
 const items=choices.map(([v,label])=>{const b=button(label,()=>{items.forEach(([key,x])=>x.setAttribute('aria-pressed',String(key===v)));onchange(v);});b.setAttribute('aria-pressed',String(v===value));row.append(b);return [v,b];});return row;
}
function table(headers,rows,cls=''){
 const wrap=make('div',null,'ra-table '+cls),t=make('table'),thead=make('thead'),tr=make('tr');
 for(const h of headers){const th=make('th',h);th.scope='col';tr.append(th);}
 thead.append(tr);const tbody=make('tbody');
 for(const r of rows){const row=make('tr');for(const [i,v] of r.entries()){
  const cell=make(i===0?'th':'td');if(i===0)cell.scope='row';if(v instanceof Node)cell.append(v);else cell.textContent=v;row.append(cell);
 }tbody.append(row);}t.append(thead,tbody);wrap.append(t);return wrap;
}
function heading(title,desc){const h=make('div',null,'ra-heading');h.append(make('h3',title));if(desc)h.append(make('p',desc));return h;}
function metric(label,value,note){const b=make('div',null,'ra-metric');b.append(make('p',label),make('strong',value));if(note)b.append(make('small',note));return b;}
function svgNode(tag,attrs={},txt){const n=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(txt!=null)n.textContent=txt;return n;}
const palette=['#91a7ad','#b6a29b','#a5af95','#a79db5','#8c9fb5','#b8a77c','#92acaa','#b3a0ae'];
function stationarity(rows){
 const tolerance=.001,records=rows.map(r=>{
 const q=r.result,n=q.n,N=q.summary.atom_count,w=Math.floor(n/5),means=[];
 if(w<100||!(N>0))return {id:r.id,pass:false,reason:'Insufficient samples'};
 for(let k=2;k<5;k++){let sum=0;for(let x=k*w+1;x<=(k===4?n:(k+1)*w);x++)sum+=q.energy[x]/N;means.push(sum/(k===4?n-k*w:w));}
 const drift=Math.max(...means)-Math.min(...means);
 const rates=[3,4].map(k=>100*(q.accepted[k===4?n:(k+1)*w]-q.accepted[k*w])/(k===4?n-k*w:w));
 return {id:r.id,blockMeans_eV_per_atom:means,range_eV_per_atom:drift,acceptance_pct:rates,pass:Number.isFinite(drift)&&drift<=tolerance&&Math.abs(rates[1]-rates[0])<=2&&rates.every(v=>v>0)};
 });
 return {method:'Heuristic: last three fifths energy block mean range ≤1 meV/atom; last two fifths acceptance difference ≤2 percentage points and nonzero acceptance',energyTolerance_eV_per_atom:tolerance,records,pass:records.length>0&&records.every(r=>r.pass)};
}
function lineChart(title,units,lines,mean,{bounded=null,xBounds=null,zero=false,xLabel='Attempted MC moves',yLabel=null,exportName='plot',note='',groups=[],breakMissing=false,replicaLegend=false,referenceX=[],xInteger=null,xRange=null}={}){
 const fig=make('figure',null,'ra-chart'),head=make('div',null,'ra-chart-head');
 head.append(make('figcaption',title));fig.append(head);
 const all=lines.flatMap(l=>l.points).concat(groups.flatMap(g=>g.points.flatMap(p=>p.n>1?[{x:p.x,y:p.mean-p.sd},{x:p.x,y:p.mean+p.sd}]:[{x:p.x,y:p.mean}]))).concat(mean.flatMap(p=>p.n>1?[{x:p.x,y:p.mean-p.sd},{x:p.x,y:p.mean+p.sd}]:[{x:p.x,y:p.mean}])).filter(p=>Number.isFinite(p.y)&&Number.isFinite(p.x));
 if(!all.length){fig.append(make('p','No valid samples for this selection.'));return fig;}
 let min=Infinity,max=-Infinity,xmin=Infinity,xmax=-Infinity;
 for(const p of all){min=Math.min(min,p.y);max=Math.max(max,p.y);xmin=Math.min(xmin,p.x);xmax=Math.max(xmax,p.x);}
 const bounds=bounded??A.unitBounds(units),xBound=xBounds??(/\(at\.%\)|\(%\)/.test(xLabel)?[0,100]:null);
 const ya=A.axis(min,max,{bounds,includeZero:zero,integer:units==='moves'||units==='atoms',nonnegative:units==='moves'||units==='atoms',target:zero?10:5});
 const xa=A.axis(xRange?.[0]??xmin,xRange?.[1]??xmax,{bounds:xBound,integer:xInteger??A.countAxis(xLabel),nonnegative:A.countAxis(xLabel),target:7});
 const yl=yLabel??A.labelWithUnit(title,units);
 const g=A.layout(xa,ya,yl,xLabel),{W,H,left,right,top,bottom,px,py:scaleY}=g;
 // A statistical band may extend outside a physical fraction domain.
 // Keep mean/SD values intact and cap only the drawn interval at the domain boundary.
 const py=y=>scaleY(bounds?Math.max(ya.min,Math.min(ya.max,y)):y);
 const clipped=!!bounds&&(min<bounds[0]-1e-9||max>bounds[1]+1e-9);
 const colorFor=(l,i)=>l.color||(lines.length===1&&mean.length===0?'#267d83':palette[i%palette.length]);
 // Opt-in legend inside the SVG so exported figures retain replica identity.
 const keys=replicaLegend?lines.map((l,i)=>({label:l.label,color:colorFor(l,i)})):[];
 if(replicaLegend&&referenceX.length)keys.push({label:'Dashed: '+referenceX[0].kind,color:'#536575',dash:true});
 let kx=left,ky=H+(clipped?20:0)+16;
 for(const k of keys){const w=36+A.widthOf(k.label);if(kx>left&&kx+w>W-12){kx=left;ky+=23;}k.x=kx;k.y=ky;kx+=w;}
 const extra=keys.length?ky-H+13:clipped?20:0;
 const s=svgNode('svg',{viewBox:'0 0 '+W+' '+(H+extra),role:'img','aria-label':title,xmlns:NS,class:'sf-scientific-plot',style:'font-family:system-ui,sans-serif;min-width:400px'});
 A.axes(s,xa,ya,g,{xLabel,yLabel:yl,zero});
 if(clipped)s.append(A.text((left+right)/2,H+9,'Uncertainty clipped to physical bounds','middle',{style:'font-family:system-ui,sans-serif;font-size:12px;fill:#536575'}));
 const xy=(x,y)=>px(x).toFixed(2)+','+py(y).toFixed(2);
 const poly=(p,color,width)=>svgNode('polyline',{points:p.map(t=>xy(t.x,t.y)).join(' '),fill:'none',stroke:color,'stroke-width':width,'stroke-linecap':'round','stroke-linejoin':'round'});
 const split=(points,pred)=>{const parts=[];let block=[];for(const p of points){if(pred(p))block.push(p);else if(block.length){parts.push(block);block=[];}}if(block.length)parts.push(block);return parts;};
 const subsets=[];let block=[];
 // Do not connect a standard deviation band across points with n<2.
 for(const p of mean){if(p.n>1)block.push(p);else{if(block.length)subsets.push(block);block=[];}}if(block.length)subsets.push(block);
 for(const b of subsets){
  if(b.length>1)s.append(svgNode('polygon',{points:b.map(p=>xy(p.x,p.mean+p.sd)).concat([...b].reverse().map(p=>xy(p.x,p.mean-p.sd))).join(' '),fill:'#267d83','fill-opacity':.14}));
  else s.append(svgNode('line',{x1:px(b[0].x),x2:px(b[0].x),y1:py(b[0].mean-b[0].sd),y2:py(b[0].mean+b[0].sd),stroke:'#267d83','stroke-opacity':.5,'stroke-width':3}));
 }
 for(const [i,l] of lines.entries()){
  const color=colorFor(l,i);
  for(const p of breakMissing?split(l.points,p=>Number.isFinite(p.y)):[l.points.filter(p=>Number.isFinite(p.y))]){
   if(p.length>1){const line=poly(p,color,1.15);line.setAttribute('opacity',l.opacity??1);line.append(svgNode('title',{},l.label));s.append(line);}
   if(p.length===1)s.append(svgNode('circle',{cx:px(p[0].x),cy:py(p[0].y),r:3.2,fill:color}));
  }
 }
 for(const g of groups){
  const p=g.points.filter(p=>p.n),bands=[];let b=[];
  for(const q of breakMissing?g.points:p){if(q.n>1)b.push(q);else if(b.length){bands.push(b);b=[];}}if(b.length)bands.push(b);
  for(const a of bands)if(!g.scatter&&a.length>1)s.append(svgNode('polygon',{points:a.map(q=>xy(q.x,q.mean+q.sd)).concat([...a].reverse().map(q=>xy(q.x,q.mean-q.sd))).join(' '),fill:g.color,'fill-opacity':.12}));
  if(g.scatter){for(const q of p){if(q.n>1&&q.sd!==null){s.append(svgNode('line',{x1:px(q.x),x2:px(q.x),y1:py(q.mean-q.sd),y2:py(q.mean+q.sd),stroke:g.color,'stroke-width':2}));for(const v of [q.mean-q.sd,q.mean+q.sd])s.append(svgNode('line',{x1:px(q.x)-4,x2:px(q.x)+4,y1:py(v),y2:py(v),stroke:g.color,'stroke-width':2}));}const dot=svgNode('circle',{cx:px(q.x),cy:py(q.mean),r:4.5,fill:g.color});dot.append(svgNode('title',{},g.label+' · '+plus(q)+' · N='+q.n));s.append(dot);}}
  else for(const seg of breakMissing?split(g.points,q=>q.n>0):[p]){if(seg.length>1)s.append(poly(seg.map(q=>({x:q.x,y:q.mean})),g.color,2.8));else if(seg.length)s.append(svgNode('circle',{cx:px(seg[0].x),cy:py(seg[0].mean),r:4,fill:g.color}));}
 }
 if(mean.length){
  const p=mean.filter(p=>p.n).map(p=>({x:p.x,y:p.mean}));
  if(p.length>1)s.append(poly(p,'#176e75',2.9));else if(p.length)s.append(svgNode('circle',{cx:px(p[0].x),cy:py(p[0].y),r:4,fill:'#176e75'}));
 }
 for(const ref of referenceX){
  if(!Number.isFinite(ref.x)||ref.x<xa.min||ref.x>xa.max)continue;
  const i=lines.findIndex(l=>l.label===ref.label);if(i<0)continue;
  const line=svgNode('line',{x1:px(ref.x),x2:px(ref.x),y1:top,y2:bottom,stroke:colorFor(lines[i],i),'stroke-width':2,'stroke-dasharray':'6 4','data-reference':ref.kind});
  line.append(svgNode('title',{},ref.label+' · '+ref.kind+': '+fmt(ref.x,12)));s.append(line);
 }
 for(const k of keys){s.append(svgNode('line',{x1:k.x,x2:k.x+19,y1:k.y-4,y2:k.y-4,stroke:k.color,'stroke-width':2,...(k.dash?{'stroke-dasharray':'6 4'}:{})}),A.text(k.x+24,k.y,k.label,'start',{style:'font-family:system-ui,sans-serif;font-size:13px;fill:#536575'}));}
 fig.append(s);
 head.append(button('SVG',()=>{const hovering=probe.parentNode===s;if(hovering)probe.remove();try{save(exportName+'.svg',new XMLSerializer().serializeToString(s),'image/svg+xml');}finally{if(hovering)s.append(probe);}}));
 const legend=make('div',null,'ra-legend');
 if(lines.length&&!replicaLegend)legend.append(make('span',lines.length===1?lines[0].label:'Individual replicas','ra-key individual'));
 if(mean.length){legend.append(make('span','Replica mean','ra-key average'));if(mean.some(p=>p.n>1))legend.append(make('span','±1 sample SD','ra-key spread'));}
 if((lines.length&&!replicaLegend)||mean.length)fig.append(legend);
 // Inspect the nearest actual displayed sample without modifying the data.
 const description=(note||'Move over the plot to inspect samples.')+(clipped?' Intervals extending beyond the physical range are visually capped; exported data retain the full uncertainties.':'');
 const info=make('p',description,'ra-chart-note');fig.append(info);
 const probe=svgNode('line',{y1:top,y2:bottom,stroke:'#8195a1','stroke-dasharray':'3 4','pointer-events':'none'});
 const xpoints=[...new Set((mean.length?mean:lines.flatMap(l=>l.points)).map(p=>p.x))].sort((a,b)=>a-b),byX=new Map(mean.map(p=>[p.x,p]));
 s.addEventListener('pointermove',e=>{
  if(!xpoints.length)return;const rect=s.getBoundingClientRect(),v=xa.min+(xa.max-xa.min)*((e.clientX-rect.left)*W/rect.width-left)/(right-left);
  let l=0,r=xpoints.length-1;while(l<r){const k=(l+r)>>1;if(xpoints[k]<v)l=k+1;else r=k;}
  if(l>0&&Math.abs(xpoints[l-1]-v)<Math.abs(xpoints[l]-v))l--;
  const x=xpoints[l],p=byX.get(x);probe.setAttribute('x1',px(x));probe.setAttribute('x2',px(x));if(probe.parentNode!==s)s.append(probe);
  const raw=lines.map(line=>({id:line.label,v:line.points.find(t=>t.x===x)?.y})).filter(t=>Number.isFinite(t.v));
  info.textContent=xLabel+' '+fmt(x,12)+(p?' · Mean '+plus(p)+' · N='+p.n:raw.length?' · '+raw.map(t=>t.id+' '+fmt(t.v,6)).join(' · '):'');
 });
 s.addEventListener('pointerleave',()=>{probe.remove();info.textContent=description;});
 return fig;
}
function gridSteps(n,stride){const x=[];for(let i=0;i<=n;i+=stride)x.push(i);if(x.at(-1)!==n)x.push(n);return x;}
function tracePoints(r,metric,window,mode){
 const stride=Math.max(1,Math.ceil(r.n/850)),out=[];
 const at=x=>R.sampleAt(r,x,metric,window,mode);
 if(metric==='acceptance'||stride===1)return gridSteps(r.n,stride).map(x=>({x,y:at(x)})).filter(p=>Number.isFinite(p.y));
 // Retain min/max of each energy bucket, including discontinuous jumps.
 for(let start=0;start<=r.n;start+=stride){
  const end=Math.min(r.n,start+stride-1);let low=start,high=start;
  for(let i=start;i<=end;i++){if(!Number.isFinite(at(low))||at(i)<at(low))low=i;if(!Number.isFinite(at(high))||at(i)>at(high))high=i;}
  for(const x of [...new Set([start,low,high,end])].sort((a,b)=>a-b))if(Number.isFinite(at(x)))out.push({x,y:at(x)});
 }return out;
}
function meanPoints(rows,metric,window,mode){
 if(!rows.length)return [];
 const n=Math.min(...rows.map(r=>r.result.n));
 const stride=Math.max(1,Math.ceil(n/1000));
 return gridSteps(n,stride).map(x=>({x,...R.stats(rows.map(r=>R.sampleAt(r.result,x,metric,window,mode)))})).filter(p=>p.n);
}
function exportTrace(rows,eligible,window,mode,stage){
 const max=Math.max(0,...rows.map(r=>r.result.n));
 const esc=mode==='atom'?'eV_per_atom':mode==='relative'?'delta_eV':'eV';
 const header=['attempt',...rows.flatMap(r=>[r.id+'_energy_'+esc,r.id+'_acceptance_pct']),'energy_mean_'+esc,'energy_sample_sd_'+esc,'energy_N','acceptance_mean_pct','acceptance_sample_sd_pct','acceptance_N','acceptance_window_attempts'];
 const chunks=[header.join(',')+'\n'];let chunk=[];
 for(let x=0;x<=max;x++){
  const en=r=>R.sampleAt(r.result,x,'energy',window,mode),ac=r=>R.sampleAt(r.result,x,'acceptance',window,mode);
  const e=R.stats(eligible.map(en)),a=R.stats(eligible.map(ac));
  chunk.push([x,...rows.flatMap(r=>[en(r),ac(r)]),e.mean,e.sd,e.n,a.mean,a.sd,a.n,window].map(csvCell).join(','));
  if(chunk.length===2000){chunks.push(chunk.join('\n')+'\n');chunk=[];}
 }
 if(chunk.length)chunks.push(chunk.join('\n')+'\n');
 // Blob accepts chunks without making another complete copy of the CSV.
 if(archiveCapture){archiveCapture.set('mc_'+stage+'_trajectories.csv',new Blob(chunks,{type:'text/csv'}));return;}
 const url=URL.createObjectURL(new Blob(chunks,{type:'text/csv'})),a=make('a');a.href=url;a.download='mc_'+stage+'_trajectories.csv';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);
}
function label(system,t){const s=system.typeMap?.[t];return typeof s==='string'&&/^[A-Z][a-z]?$/.test(s)?s+(Object.values(system.typeMap).filter(x=>x===s).length>1?' (type '+t+')':''):'Type '+t;}
function tile(title,subtitle,icon,color){
 const d=make('details',null,'ra-panel'),h=make('summary');
 h.style.cssText='display:flex;align-items:center;gap:12px;cursor:pointer;padding:8px 0;font-size:16px';
 const mark=make('span',icon);mark.style.cssText='font-size:25px;color:'+color;
 const text=make('span');text.append(make('strong',title),make('p',subtitle,'ra-muted'));text.lastChild.style.margin='3px 0 0';
 const arrow=make('span','▸');arrow.style.marginLeft='auto';d.addEventListener('toggle',()=>arrow.textContent=d.open?'▾':'▸');h.append(mark,text,arrow);d.append(h);const body=make('div');body.style.marginTop='16px';d.append(body);return {d,body};
}
function csroPanel(data,selection,into){
 const {g,system}=data;
 const verified=selection.filter(r=>r.eligible);
 const tileCSRO=tile('Chemical Short-Range Order','Warren–Cowley parameters · evolution and final states','◇','#527f9b');
 const panel=tileCSRO.body;panel.className='ra-csro';into.append(tileCSRO.d);
 if(verified.some(r=>r.result.summary?.csro_recording?.status==='recorded')||(g.ctx?.study?.objective?.id!=='csro'&&verified.some(r=>r.result.summary?.csro_recording||r.result.summary?.interstitial_type!=null||r.source?.has('csro_pairs.csv')))){
  let loaded=false;
  tileCSRO.d.addEventListener('toggle',()=>{if(tileCSRO.d.open&&!loaded){loaded=true;window.SFStatisticsView.pairCSRO(panel,g,verified);}});
  return;
 }
 const byRow=verified.map(r=>({row:r,frames:R.structureFiles(r)}));
 const available=byRow.filter(r=>r.frames.length);
 panel.append(make('p','Negative unlike-pair α indicates preferential unlike neighbors; zero is the random-mixing reference.'));
 window.SFStatisticsView.csro(panel,g,verified);
 const info=g.ctx?.meta?.configuration?.interstitials??null;
 const mixed=!!info&&Number.isSafeInteger(info.host_atom_count)&&info.host_atom_count<Math.max(0,...verified.map(r=>r.result.summary?.atom_count??0));
 const reportsMixed=verified.some(r=>Object.keys(r.result.summary?.interstitial_site_counts??{}).length||r.result.summary?.interstitial_type!=null);
 if(verified.some(r=>r.result.summary?.interstitial_type!=null)||(reportsMixed||mixed||info)&&(!info||info.schema!=='simsforge.crystal-interstitials.v1'||!info.grid||!Number.isSafeInteger(info.host_atom_count)||info.host_atom_count<=0||verified.some(r=>info.host_atom_count>r.result.summary.atom_count))){panel.append(make('p','Sublattice-resolved CSRO needs the original crystalLab site-grid metadata. Import the complete results folder, including metadata.json. Arbitrary insertion-site catalogs are not supported.','ra-muted'));return;}
 const families=mixed?['host','oct','tet']:['host'];
 const names={host:'Substitutional → substitutional',oct:'Octahedral → substitutional',tet:'Tetrahedral → substitutional'};
 if(mixed)panel.append(make('p','Each interstitial is the central atom; neighbors and random-mixing concentrations are counted only on the host lattice. Occupied octahedral and tetrahedral sites are resolved independently in each snapshot. These sublattice-specific results are included in the analysis ZIP, not the legacy CSRO Knowledge Library records.','ra-muted'));
 if(!available.length){panel.append(make('p','No structures are available for optional snapshot-based CSRO. For that calculation, import mc_'+g.stage+'/end.data, final.data or snapshot_*.dump.','ra-muted'));return;}
 if(system.geometry&&system.geometry!=='bulk'){panel.append(make('p','Bulk shell CSRO is not enabled for this geometry. A grain boundary, surface, defect or multiphase structure needs a spatially resolved method.','ra-muted'));return;}
 if(Array.isArray(system.boundary)&&system.boundary.join(' ')!=='p p p'){panel.append(make('p','Bulk shell CSRO requires periodic boundaries in all three directions.','ra-muted'));return;}
 const tools=make('div',null,'ra-controls'), shell=select('Neighbor shell',[[1,'1st shell'],[2,'2nd shell'],[3,'3rd shell'],['all','All three shells']],1);
 const parent=select('Parent lattice',[['','Choose lattice'],['FCC','FCC'],['BCC','BCC']],system.parent||'');
 const alatLabel=make('label','Lattice parameter override (Å)','ra-field'),alat=make('input');alat.type='number';alat.min='0.01';alat.step='any';alat.placeholder='Auto from snapshot';alatLabel.append(alat);
 const mode=select('Structures',[['final','Final states'],['all','Final + evolution']],'all');
 const run=button('Calculate CSRO',calculate,true),stop=button('Cancel',()=>{activeToken++;worker?.terminate();worker=null;run.disabled=false;stop.hidden=true;status.textContent='Calculation canceled.';});
 stop.hidden=true;const status=make('p','','ra-muted'),output=make('div');
 tools.append(shell.l,parent.l,alatLabel,mode.l,run,stop);panel.append(tools,status,output);
 let calculatedSettings=null;
 const files=byRow.flatMap(({row,frames})=>frames.map(f=>({...f,id:row.id,periodic:Array.isArray(system.boundary)&&system.boundary.join(' ')==='p p p',expected:row.result.populationAt?row.result.populationAt(f.attempt):row.result.summary.type_populations_final,expectedFamilies:f.final?row.result.summary.interstitial_occupancy_final??null:null})));
 const finalNum=files.filter(f=>f.final).length;
 status.textContent=finalNum+' verified stage-end structure'+(finalNum===1?'':'s')+' · '+files.filter(f=>!f.final).length+' earlier snapshot'+(files.filter(f=>!f.final).length===1?'':'s')+' available. Shell distances must match the selected parent within ±5%.';
 let activeToken=0;
 function calculate(){
  if(!['FCC','BCC'].includes(parent.s.value)||(alat.value!==''&&!((alat.value===''?null:Number(alat.value))>0))){status.textContent='Choose the parent lattice and leave the override blank for automatic inference, or enter a positive value.';return;}
  const tasks=files.filter(f=>mode.s.value==='all'||f.final);
  if(!tasks.length){status.textContent='No stage-end structure was saved. Choose Final + evolution for the available snapshots.';return;}
  const shells=shell.s.value==='all'?[1,2,3]:[Number(shell.s.value)];
  calculatedSettings={parent:parent.s.value,latticeParameterA:(alat.value===''?null:Number(alat.value)),nominalLatticeParameterA:system.latticeParameterA??null,latticeParameterMode:alat.value===''?(mixed?'snapshot_host_volume':'snapshot_volume'):'manual',shell:shells.length===1?shells[0]:null,shells,centralFamilies:families,neighborFamily:'host',normalization:'host_site_fraction',hostAtomCount:info?.host_atom_count??null,mode:mode.s.value};
  const key=JSON.stringify([g.base,g.stage,selection.map(r=>r.id),parent.s.value,(alat.value===''?null:Number(alat.value)),shell.s.value,mode.s.value]);
  if(cache.has(key)){renderAll(cache.get(key),output);status.textContent='Loaded cached CSRO calculations for these structures.';return;}
  worker?.terminate();worker=null;output.replaceChildren();delete output.analysisProvenance;run.disabled=true;stop.hidden=false;
  const token=++activeToken,gen=generation,results=[];
  try{worker=new Worker('csro-worker.js?v=0215');}catch(e){status.textContent='Browser worker could not start: '+e.message;run.disabled=false;stop.hidden=true;return;}
  status.textContent='Calculating '+tasks.length+' structures…';
  worker.onmessage=e=>{
   if(token!==activeToken||gen!==generation||!panel.isConnected)return;
   const m=e.data;
   if(m.type==='frame'){results.push(m);status.textContent='Analyzed '+m.done+' of '+m.total+' structure / shell / sublattice combinations.';}
   if(m.type==='done'){worker?.terminate();worker=null;run.disabled=false;stop.hidden=true;cache.set(key,results);status.textContent=results.filter(x=>x.result&&!x.result.empty).length+' validated calculations · '+results.filter(x=>x.result?.empty).length+' empty central sublattices · '+results.filter(x=>x.error).length+' rejected.';renderAll(results,output);}
  };
  worker.onerror=e=>{if(gen!==generation||token!==activeToken)return;worker?.terminate();worker=null;run.disabled=false;stop.hidden=true;status.textContent='CSRO worker failed: '+(e.message||'Could not process snapshots.');};
  worker.postMessage({tasks,parent:parent.s.value,a:(alat.value===''?null:Number(alat.value)),shells,families,info:mixed?info:null});
 }
 function renderAll(frames,output){
  output.replaceChildren();output.classList.add('ra-csro-output');
  output.analysisProvenance={...calculatedSettings,frames:frames.map(f=>({replica:f.id,attempt:f.attempt,final:f.final,shell:f.shell,centralFamily:f.family,neighborFamily:'host',empty:f.result?.empty??false,hostAtomCount:f.result?.hostCount??null,coordination:f.result?.coordination??null,radiusA:f.result?.radius??null,latticeParameterA:f.result?.latticeParameterA??null,inferredLatticeParameterA:f.result?.inferredLatticeParameterA??null,error:f.error??null}))};
  for(const sh of calculatedSettings.shells)for(const family of families){
   const set=frames.filter(f=>f.shell===sh&&f.family===family);
   if(set.every(f=>f.result?.empty)){output.append(make('p',names[family]+' · shell '+sh+': no occupied central sites in these snapshots; α is undefined.','ra-muted'));continue;}
   const section=make('div',null,'ra-panel');
   section.append(heading(names[family]+' · shell '+sh,'Host-neighbor coordination and composition are evaluated separately for this central-site family.'));
   output.append(section);renderFrames(set,sh,family,section);
  }
 }
 function renderFrames(frames,sh,family,output){
  const tag='csro_'+(mixed?family+'_':'')+'shell_'+sh;
  const good=frames.filter(f=>f.result&&!f.result.empty),errors=frames.filter(f=>f.error),finals=good.filter(f=>f.final),empty=frames.filter(f=>f.result?.empty);
  if(empty.length)output.append(make('p',empty.length+' snapshots have no occupied central sites in this family; α is undefined there.','ra-muted'));
  if(!good.length)output.append(make('p','No saved structure passed the shell validation.','warn'));
  if(good.length){
   const parameters=good.map(f=>f.result.latticeParameterA),min=Math.min(...parameters),max=Math.max(...parameters);
   output.append(make('p','Lattice parameter used: '+min.toFixed(5)+(max-min>1e-8?'–'+max.toFixed(5):'')+' Å · '+(calculatedSettings.latticeParameterMode==='manual'?'manual override':'inferred independently from each snapshot volume and host atom count')+' · '+good[0].result.coordination+' host neighbors per center.','ra-muted'));
   const species=[...new Set(good.flatMap(f=>f.result.species))].sort((a,b)=>a-b),labels=species.map(t=>label(system,t)),pair=(f,i,j)=>{
    if(!f.result||f.result.empty)return NaN;
    const a=f.result.species.indexOf(species[i]),b=f.result.species.indexOf(species[j]);const v=a>=0&&b>=0?f.result.alpha[a]?.[b]:null;return Number.isFinite(v)?v:NaN;
   };
   const centers=new Set(good.flatMap(f=>f.result.centralSpecies)),neighbors=new Set(good.flatMap(f=>f.result.neighborSpecies));
   const pairList=species.flatMap((t,i)=>centers.has(t)?species.flatMap((u,j)=>neighbors.has(u)&&(family!=='host'||i<=j)?[{i,j,name:labels[i]+(family==='host'?' – ':' → ')+labels[j]}]:[]):[]);
   if(finals.length){
    const finalWrap=make('div',null,'ra-csro-final');
    finalWrap.append(heading('Final-state CSRO · shell '+sh,'Mean ± sample standard deviation across '+finals.length+' verified final '+(finals.length===1?'structure':'structures')+'. '+(family==='host'?'Each reciprocal pair is shown once.':'The interstitial is always the central species.')));
    const pairs=pairList;
    const records=pairs.map(p=>({...p,values:finals.map(f=>({id:f.id,y:pair(f,p.i,p.j)})).filter(v=>Number.isFinite(v.y))}));
    const K=window.SFKnowledge;
    if(K&&!mixed)K.saveQuiet(K.csro({...data,rows:verified},{...calculatedSettings,shell:sh,finalLatticeParameters:finals.map(f=>({replica:f.id,latticeParameterA:f.result.latticeParameterA,inferredLatticeParameterA:f.result.inferredLatticeParameterA}))},records.map(p=>({pair:[species[p.i],species[p.j]],values:p.values,statistics:R.stats(p.values.map(v=>v.y))}))));
    const values=records.flatMap(p=>{const st=R.stats(p.values.map(v=>v.y));return p.values.map(v=>v.y).concat(st.n?[st.mean-(st.sd??0),st.mean+(st.sd??0)]:[]);});
    const axis=A.axis(Math.min(0,...values),Math.max(0,...values),{includeZero:true,target:10}),lo=axis.min,hi=axis.max;
    const L=Math.ceil(48+Math.max(...axis.ticks.map(v=>A.widthOf(A.tick(v,axis))))),pairWidth=Math.ceil(Math.max(76,...records.map(p=>A.widthOf(p.name)+16)));
    const W=Math.max(650,records.length*pairWidth+L+26),H=Math.max(330,axis.ticks.length*24+84),B=H-66,T=22,step=(W-L-24)/records.length;
    const y=v=>B-(v-lo)/(hi-lo)*(B-T),x=i=>L+step*(i+.5);
    const svg=svgNode('svg',{viewBox:'0 0 '+W+' '+H,role:'img','aria-label':'Final-state CSRO by species pair',xmlns:NS,class:'sf-scientific-plot',style:'font-family:system-ui,sans-serif;min-width:'+Math.max(400,records.length*pairWidth+L+24)+'px'});
    for(const v of axis.ticks){svg.append(svgNode('line',{x1:L,x2:W-24,y1:y(v),y2:y(v),stroke:'#e3e9ed'}),A.text(L-9,y(v)+5,A.tick(v,axis),'end'));}
    svg.append(svgNode('path',{d:'M'+L+' '+T+'V'+B+'H'+(W-24),stroke:'#a8b6bf',fill:'none'}),svgNode('line',{x1:L,x2:W-24,y1:y(0),y2:y(0),stroke:'#8798a4','stroke-width':2.5}));
    records.forEach((p,i)=>{
     const c='hsl('+((i*137.508+195)%360)+' 42% 43%)',st=R.stats(p.values.map(v=>v.y));
     if(st.n){const cx=x(i);if(st.sd!==null){svg.append(svgNode('line',{x1:cx,x2:cx,y1:y(st.mean-st.sd),y2:y(st.mean+st.sd),stroke:c,'stroke-width':2}));for(const v of [st.mean-st.sd,st.mean+st.sd])svg.append(svgNode('line',{x1:cx-5,x2:cx+5,y1:y(v),y2:y(v),stroke:c,'stroke-width':2}));}const dot=svgNode('circle',{cx,cy:y(st.mean),r:5,fill:c});dot.append(svgNode('title',{},plus(st)+' · N='+st.n));svg.append(dot);}
     svg.append(A.text(x(i),B+23,p.name));
    });
    svg.append(A.text(18,(T+B)/2,'Warren–Cowley α','middle',{transform:'rotate(-90 18 '+((T+B)/2)+')'}),A.text((L+W-24)/2,H-12,'Species pair'));
    const fig=make('figure',null,'ra-chart');fig.style.overflowX='auto';fig.append(svg,make('p','Mean ± sample SD. Individual replica values are retained in the CSV.','ra-muted'),button('SVG',()=>save(tag+'_final.svg',new XMLSerializer().serializeToString(svg),'image/svg+xml')));
    finalWrap.append(fig);
    output.append(finalWrap);
   }else output.append(make('p','No verified stage-end structure passed validation; final-state statistics are withheld.','warn'));
   const pairs=pairList.map(p=>[p.i+':'+p.j,p.name]);
   const active=new Set(pairs.map(p=>p[0])),legend=make('div',null,'ra-controls');
   const colors=pairs.map((_,i)=>'hsl('+((i*137.508+195)%360)+' 42% 43%)');
   pairs.forEach(([key,name],i)=>{const b=button(name,()=>{if(active.has(key))active.delete(key);else active.add(key);b.setAttribute('aria-pressed',String(active.has(key)));b.style.opacity=active.has(key)?'1':'.45';draw();});b.style.borderBottom='3px solid '+colors[i];b.setAttribute('aria-pressed','true');legend.append(b);});
   const plot=make('div'),draw=()=>{
    const lines=[],means=[];
    for(const [k,[key,name]] of pairs.entries()){
     if(!active.has(key))continue;
     const [i,j]=key.split(':').map(Number),by=new Map();
     for(const f of frames){if(!by.has(f.id))by.set(f.id,[]);by.get(f.id).push({x:f.attempt,y:pair(f,i,j)});}
     for(const [id,points] of by)lines.push({label:name+' · '+id,color:colors[k],opacity:.25,points:points.sort((a,b)=>a.x-b.x)});
     const xs=[...new Set(frames.map(f=>f.attempt))].sort((a,b)=>a-b);
     means.push({label:name,color:colors[k],points:xs.map(x=>({x,...R.stats(good.filter(f=>f.attempt===x).map(f=>pair(f,i,j)))}))});
    }
    plot.replaceChildren(lineChart('CSRO evolution','α',lines,[],{zero:true,yLabel:'Warren–Cowley α',exportName:tag,groups:means,breakMissing:true,note:'Saved attempts only. Bold lines are pair means; shading is ±1 sample SD.'}));
   };
   draw();
   const actions=make('div',null,'ra-controls');
   actions.append(button('Export CSRO CSV',()=>{
    const arr=good.flatMap(f=>pairList.map(({i,j})=>[f.id,f.attempt,f.final,sh,family,'host',species[i],species[j],pair(f,i,j),f.result.coordination,f.result.radius,f.result.latticeParameterA,f.result.hostCount,f.result.centralCounts[species[i]]??0,f.result.hostCounts[species[j]]??0]));
    csv('mc_'+g.stage+'_'+tag+'.csv',['replica','attempt','is_final','shell','central_sublattice','neighbor_sublattice','central_type','neighbor_type','alpha','coordination','shell_radius_A','lattice_parameter_A','host_atom_count','central_species_count','neighbor_species_count'],arr);
   }),button('Export CSRO statistics CSV',()=>{
    const times=[...new Set(good.map(f=>f.attempt))].sort((a,b)=>a-b),values=[];
    const add=(scope,x,frames)=>pairList.forEach(({i,j})=>{
     const st=R.stats(frames.map(f=>pair(f,i,j)));values.push([scope,x,sh,family,'host',species[i],species[j],st.mean,st.sd,st.n]);
    });
    for(const x of times)add('attempt',x,good.filter(f=>f.attempt===x));
    if(finals.length)add('final','',finals);
    csv('mc_'+g.stage+'_'+tag+'_statistics.csv',['scope','attempt','shell','central_sublattice','neighbor_sublattice','central_type','neighbor_type','mean_alpha','sample_sd','N'],values);
   }));
   output.append(legend,plot,actions);legend.style.cssText='justify-content:center;margin:12px 0 4px;gap:6px';
  }
  if(errors.length){
   const details=make('details',null,'ra-errors');details.append(make('summary',errors.length+' rejected structure'+(errors.length===1?'':'s')+' (view reasons)'));
   const ul=make('ul');for(const f of errors)ul.append(make('li',f.id+' · attempt '+f.attempt+': '+f.error));details.append(ul);output.append(details);
  }
 }
}
async function zipFiles(files){
 const enc=new TextEncoder(),parts=[],central=[];let offset=0,size=0;
 const crcTable=Uint32Array.from({length:256},(_,i)=>{for(let k=0;k<8;k++)i=i&1?0xedb88320^(i>>>1):i>>>1;return i>>>0;});
 const header=n=>{const bytes=new Uint8Array(n),v=new DataView(bytes.buffer);return {bytes,u16:(i,x)=>v.setUint16(i,x,true),u32:(i,x)=>v.setUint32(i,x,true)};};
 if(files.size>65535)throw Error('Too many files for ZIP export.');
 for(const [name,blob] of files){
  const n=enc.encode(name),data=new Uint8Array(await blob.arrayBuffer());let crc=0xffffffff;
  for(const b of data)crc=crcTable[(crc^b)&255]^(crc>>>8);crc=(crc^0xffffffff)>>>0;
  if(offset+data.length+n.length+30>0xffffffff)throw Error('Archive exceeds ZIP32 limit.');
  const h=header(30);h.u32(0,0x04034b50);h.u16(4,20);h.u16(6,2048);h.u16(12,33);h.u32(14,crc);h.u32(18,data.length);h.u32(22,data.length);h.u16(26,n.length);
  const c=header(46);c.u32(0,0x02014b50);c.u16(4,20);c.u16(6,20);c.u16(8,2048);c.u16(14,33);c.u32(16,crc);c.u32(20,data.length);c.u32(24,data.length);c.u16(28,n.length);c.u32(42,offset);
  parts.push(h.bytes,n,data);central.push(c.bytes,n);offset+=30+n.length+data.length;size+=46+n.length;
 }
 if(offset+size+22>0xffffffff)throw Error('Archive exceeds ZIP32 limit.');
 const e=header(22);e.u32(0,0x06054b50);e.u16(8,files.size);e.u16(10,files.size);e.u32(12,size);e.u32(16,offset);
 return new Blob([...parts,...central,e.bytes],{type:'application/zip'});
}
function render(data,into){
 const {g,rows,system}=data;const shell=make('div',null,'ra-dashboard');into.append(shell);
 const controls=make('div',null,'ra-toolbar'),scope=select('Replica view',[['all','All replicas'],...rows.map(r=>[r.id,r.id+' · '+r.status])],'all');
 const stages=rows.filter(r=>r.result),verified=rows.filter(r=>r.eligible);
 const title=make('div');title.append(make('h3','Canonical MC'+(g.stage?' · Stage '+g.stage:'')),make('p',g.ctx.study?.exportId?'Study '+g.ctx.study.exportId:'Imported stage records','ra-muted'));
 controls.append(title,scope.l);shell.append(controls);
 const out=make('div');shell.append(out);
 let energyMode='atom',windowSize=Math.max(1,Math.min(1000,Math.round((Math.max(1,...stages.map(r=>r.result.n))*.01)/10)*10));
 if(!stages.some(r=>r.result.summary?.atom_count))energyMode='total';
 const paint=()=>{
  worker?.terminate();worker=null;generation++;out.replaceChildren();
  const selected=scope.s.value==='all'?rows:rows.filter(r=>r.id===scope.s.value),visible=selected.filter(r=>r.result),valid=selected.filter(r=>r.eligible);
  const s=valid[0]?.result.summary??visible[0]?.result.summary;
  const energy=r=>r.result.energy[r.result.n]/r.result.summary.atom_count;
  const acceptance=r=>100*r.result.accepted[r.result.n]/r.result.n;
  const metrics=make('div',null,'ra-metrics'),e=R.stats(valid.map(energy)),a=R.stats(valid.map(acceptance));
  metrics.append(metric('Verified replicas',valid.length+' / '+selected.length,'Included in statistics'),
   metric('Final U (eV/atom)',plus(e),e.n>1?'Mean ± sample SD':e.n?'Verified stage endpoint':'No verified stage'),
   metric('Overall acceptance (%)',plus(a),a.n>1?'Mean ± sample SD':a.n?'Accepted / attempted':'No verified stage'),
   metric('Temperature',s?fmt(s.temperature_K)+' K':'—',s?fmt(s.atom_count,12)+' atoms · '+fmt(s.attempts,12)+' attempts':''));
  const failed=selected.some(r=>/failed|invalid|error/i.test(r.status));
  const healthy=selected.length>0&&selected.every(r=>r.eligible),eq=stationarity(valid);
  const health=tile('Simulation Statistics & Health',valid.length+' / '+selected.length+' verified · '+(failed?'Execution or validation failure':healthy?(eq.pass?'Execution verified; stationarity criteria satisfied':'Execution verified; equilibration uncertain'):'Incomplete or unverified results'),'♥',failed?'#b84d48':healthy&&eq.pass?'#478568':'#b58a38');
  out.append(health.d);const statsBody=health.body;statsBody.append(metrics,heading('Equilibration diagnostic',eq.method+'. This is not proof of equilibrium.'),table(['Replica','Late energy range (meV/atom)','Diagnostic'],eq.records.map(r=>[r.id,fmt(r.range_eV_per_atom*1000),r.pass?'Stationary':'Uncertain'])));
  window.SFStatisticsView.mc(statsBody,valid);
  if(valid.some(r=>r.result.moveFamilies)){
   const entries=valid.flatMap(r=>Object.entries(r.result.moveFamilies??{}).filter(([,v])=>v.attempts).map(([f,v])=>[r.id,f,fmt(v.attempts,12),fmt(v.accepted,12),fmt(v.rejected,12),fmt(v.unavailable,12),fmt(100*v.accepted/v.attempts,5)+'%']));
   statsBody.append(heading('Acceptance by move family','Unavailable proposals are counted separately; acceptance uses all attempted moves.'),table(['Replica','Family','Attempts','Accepted','Rejected','Unavailable','Acceptance'],entries));
  }
  if(selected.some(r=>!r.eligible))statsBody.append(make('p','Only verified, independent, compatible completed stages contribute to statistics. Other traces can be inspected separately; see Replica results.','ra-warning'));
  const charts=make('div',null,'ra-charts');
  const toolbar=make('div',null,'ra-controls');const energyPlot=make('div'),acceptPlot=make('div');
  const windowLabel=make('label','Acceptance window (attempts)','ra-field'),win=make('input');
  win.type='number';win.min='1';win.max=String(Math.max(1,...visible.map(r=>r.result.n)));win.step='1';windowSize=Math.min(windowSize,Number(win.max));win.value=windowSize;windowLabel.append(win);
  const overlay=scope.s.value==='all'?valid:visible;
  // A verified cohort is plotted together; when none are verified show only a chosen replica.
  const plotted=scope.s.value==='all'?(valid.length?valid:visible.length===1?visible:[]):visible;
  const draw=()=>{
   const window=windowSize,unit=energyMode==='atom'?'eV/atom':'eV',energyTitle=energyMode==='relative'?'Change in potential energy':'Potential energy';
   const means=scope.s.value==='all'&&overlay.length>1?overlay:[];
   energyPlot.replaceChildren(lineChart(energyTitle,unit,plotted.map(r=>({label:r.id,points:tracePoints(r.result,'energy',window,energyMode)})),meanPoints(means,'energy',window,energyMode),{exportName:'mc_'+g.stage+'_energy',note:'Accepted-state energy after each attempted move. Lines are display-sampled; CSV retains every attempt.'}));
   acceptPlot.replaceChildren(lineChart('Windowed acceptance','%',plotted.map(r=>({label:r.id,points:tracePoints(r.result,'acceptance',window,energyMode)})),meanPoints(means,'acceptance',window,energyMode),{bounded:[0,100],exportName:'mc_'+g.stage+'_acceptance',note:'Trailing '+window+'-attempt window; uses available earlier moves for the first window.'}));
  };
  const opts=[['atom','eV/atom'],['total','Total eV'],['relative','Δ from initial']];
  toolbar.append(segmented(opts,energyMode,v=>{energyMode=v;draw();}),windowLabel,button('Export trajectories CSV',()=>exportTrace(plotted,valid,windowSize,energyMode,g.stage||'stage')));
  win.onchange=()=>{if(!win.checkValidity()||!Number.isInteger(win.valueAsNumber))return;windowSize=win.valueAsNumber;draw();};
  if(plotted.length){draw();charts.append(energyPlot,acceptPlot);statsBody.append(toolbar,charts);}
  else statsBody.append(make('p','Choose a replica to inspect its trace. No cohort is eligible for an all-replica plot.','ra-muted'));
  const diagnostics=make('div',null,'ra-panel');
  diagnostics.append(heading('Replica results','Final values are stage endpoints, not equilibrium averages.'));
  const records=selected.map(r=>{
   const q=r.result?.summary,status=make('div',r.status,r.eligible?'ra-status ok':'ra-status other');status.title=r.note;
   return [r.id,status,q?String(q.seed):'—',r.result?fmt(r.result.n,12):'—',r.result?fmt(acceptance(r),5)+'%':'—',r.result&&q?.atom_count?fmt(energy(r),8):'—',fmt(q?.mpi_ranks,3),q?.wall_seconds!=null?fmt(q.wall_seconds,5)+' s':'—',fmt(q?.attempts_per_second,5)];
  });
  diagnostics.append(table(['Replica','Status','Seed','Attempts','Accepted','Final U / atom (eV)','MPI ranks','Wall time','Moves/s'],records));
  if(selected.some(r=>!r.eligible)){const detail=make('details');detail.append(make('summary','Import and verification notes'));const ul=make('ul');for(const r of selected.filter(r=>!r.eligible))ul.append(make('li',r.id+': '+r.note));detail.append(ul);diagnostics.append(detail);}
  diagnostics.append(button('Export replica summary CSV',()=>csv('mc_'+g.stage+'_replicas.csv',['replica','status','included','seed','attempts','accepted','acceptance_pct','final_energy_eV','final_energy_eV_per_atom','mpi_ranks','wall_seconds','attempts_per_second','note'],selected.map(r=>[r.id,r.status,r.eligible,r.result?.summary?.seed,r.result?.n,r.result?.accepted[r.result?.n],r.result?acceptance(r):null,r.result?.energy[r.result?.n],r.result?.summary?.atom_count?energy(r):null,r.result?.summary?.mpi_ranks,r.result?.summary?.wall_seconds,r.result?.summary?.attempts_per_second,r.note]))));
  statsBody.append(diagnostics);
  if(valid.length&&s){
   const pop=make('div',null,'ra-panel');pop.append(heading('Composition conservation','Canonical swaps preserve atom-type populations. Verified summaries agree at the initial and final state.'));
   const counts=Object.entries(s.type_populations_initial).filter(([,n])=>n>0);
   const bar=make('div',null,'ra-composition-bar');bar.setAttribute('aria-label','Initial and final composition');
   const legend=make('div',null,'ra-legend');counts.forEach(([t,n],i)=>{const b=make('div');b.style.width=100*n/s.atom_count+'%';b.style.background=palette[i%palette.length];b.title=label(system,t)+' '+fmt(100*n/s.atom_count)+' at.%';bar.append(b);const sw=make('span',label(system,t)+' · '+fmt(n,12)+' atoms ('+fmt(100*n/s.atom_count)+' at.%)');sw.style.borderLeft='4px solid '+palette[i%palette.length];sw.style.paddingLeft='7px';legend.append(sw);});pop.append(bar,legend);statsBody.append(pop);
  }
  csroPanel(data,selected,out);
  const archive=make('div',null,'ra-panel');archive.append(heading('Want it all?','Download the current analysis, including calculated CSRO, CSV data, SVG figures and provenance. Calculate CSRO first to include it.'));
  const status=make('p','','ra-muted');
  const download=button('Download analysis ZIP',async()=>{
   download.disabled=true;status.textContent='Preparing archive…';
   try{
    const files=new Map();archiveErrors=[];archiveCapture=files;
    try{
     for(const b of out.querySelectorAll('button'))if(b!==download&&(b.textContent.startsWith('Export ')||b.textContent==='SVG'))b.click();
    }finally{archiveCapture=null;}
    if(archiveErrors.length)throw Error(archiveErrors.join('; '));
    const json=(name,value)=>files.set(name,new Blob([JSON.stringify(value,null,2)],{type:'application/json'}));
    json('metadata.json',{system,study:g.ctx.study??null,stage:g.stage,replicas:selected.map(r=>({id:r.id,status:r.status,eligible:r.eligible,note:r.note,summary:r.result?.summary??null}))});
    json('health_report.json',{execution:failed?'failed':healthy?'verified':'unverified',equilibrium:'not established',stationarity:eq,replicas:selected.map(r=>({id:r.id,status:r.status,note:r.note,eligible:r.eligible}))});
    json('analysis_manifest.json',{csroSettings:out.querySelector('.ra-csro-output')?.analysisProvenance??null,version:'0.21.5',scope:scope.s.value,energyMode,acceptanceWindowAttempts:windowSize,statistics:'Sample standard deviation across eligible independent replicas',csro:'Unique reciprocal host pairs and directional interstitial-to-host pairs; periodic FCC/BCC shell analysis; only calculated results included',files:[...files.keys(),'analysis_manifest.json'],created:new Date().toISOString()});
    const blob=await zipFiles(files),url=URL.createObjectURL(blob),a=make('a');a.href=url;a.download='simsForge_analysis.zip';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);status.textContent='Archive prepared.';
   }catch(e){status.textContent='Export failed: '+e.message;}finally{archiveCapture=null;download.disabled=false;}
  },true);archive.append(download,status);out.append(archive);
  out.append(make('p','Replica spread is the sample standard deviation, not a confidence interval. Neither a decreasing energy trace nor an acceptance plateau proves equilibration.','ra-footnote'));
 };
 scope.s.onchange=paint;paint();
}
function captureExports(container,files){
 const prior=archiveCapture;archiveCapture=files;archiveErrors=[];
 try{for(const b of container.querySelectorAll('button'))if(b.textContent.startsWith('Export ')||b.textContent==='SVG')b.click();
 if(archiveErrors.length)throw Error(archiveErrors.join('; '));}finally{archiveCapture=prior;}
}
window.SFReplicaView={clear,render,tools:{make,fmt,plus,button,table,heading,metric,lineChart,tile,select,csvCell,save,zipFiles,csroPanel,captureExports,palette}};
})();




