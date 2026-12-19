/* Render metadata-driven study analysis without asking the user for duplicate settings. */
(() => {
'use strict';
const $=id=>document.getElementById(id);
const ns='http://www.w3.org/2000/svg';
const make=(tag,value,cls)=>{const n=document.createElement(tag);if(value!=null)n.textContent=value;if(cls)n.className=cls;return n};
const svgEl=(tag,attrs={},value)=>{const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(value!=null)n.textContent=value;return n};
const fmt=(x,d=6)=>new Intl.NumberFormat(undefined,{maximumSignificantDigits:d}).format(x);
const states={pending:'Pending',running:'Running',complete:'Complete',failed:'Failed',unverified:'Completion not verified'};
const formatInt=x=>fmt(x,16);
function metric(k,v){const d=make('div');d.append(make('dt',k),make('dd',v));return d}
function samplePoints(rows){
 if(rows.length<=600)return rows;
 const points=[],stride=Math.ceil(rows.length/600);
 for(let i=0;i<rows.length;i+=stride){
  let lo=i,hi=i,stop=Math.min(i+stride,rows.length);
  for(let j=i+1;j<stop;j++){if(rows[j].alpha<rows[lo].alpha)lo=j;if(rows[j].alpha>rows[hi].alpha)hi=j;}
  for(const j of [...new Set([i,lo,hi,stop-1])].sort((a,b)=>a-b))points.push(rows[j]);
 }
 return points;
}
function plot(r){
 const rows=r.trace.rows,heading=r.id+' · Warren–Cowley α vs MC sweep';
 const f=make('figure');f.append(make('figcaption',heading));
 const s=svgEl('svg',{viewBox:'0 0 530 212',role:'img','aria-label':heading,class:'study-plot'});
 const xlo=rows[0].sweep,xhi=rows.at(-1).sweep;
 let min=r.trace.mean,max=min;for(const q of rows){min=Math.min(min,q.alpha);max=Math.max(max,q.alpha)}
 const pad=(max-min)*.09||.05;min-=pad;max+=pad;
 const x=v=>xlo===xhi?295:72+445*(v-xlo)/(xhi-xlo),y=v=>166-146*(v-min)/(max-min);
 for(let i=0;i<5;i++){
  const v=min+(max-min)*i/4;
  s.append(svgEl('line',{x1:72,x2:517,y1:y(v),y2:y(v),class:'plot-grid'}),svgEl('text',{x:65,y:y(v)+5,'text-anchor':'end'},fmt(v,4)));
 }
 s.append(svgEl('path',{class:'axis',d:'M72 20V166H517',fill:'none'}),svgEl('line',{x1:72,x2:517,y1:y(r.trace.mean),y2:y(r.trace.mean),class:'target'}));
 for(const a of new Set([xlo,Math.round((xlo+xhi)/2),xhi]))s.append(svgEl('text',{x:x(a),y:186,'text-anchor':xlo===xhi?'middle':a===xhi?'end':a===xlo?'start':'middle'},formatInt(a)));
 s.append(svgEl('text',{x:295,y:205,'text-anchor':'middle'},'MC sweep'));
 if(rows.length===1)s.append(svgEl('circle',{class:'plot-dot',cx:x(xlo),cy:y(rows[0].alpha),r:4}));
 else s.append(svgEl('polyline',{class:'trace',points:samplePoints(rows).map(q=>x(q.sweep).toFixed(2)+','+y(q.alpha).toFixed(2)).join(' ')}));
 f.append(s,make('p','Dashed line: this replica’s mean. Only saved post-burn-in samples are plotted.'));
 return f;
}
function render(x){
 const {manifest:m,rows,summary,hasStatus}=x,objective=m.objective,isCsro=objective.id==='csro';
 const body=$('studyContent'),heading=$('studyTitle'),meta=$('studyMetadata');
 heading.textContent=isCsro?'Chemical short-range order (CSRO)':'Study diagnostics';
 body.replaceChildren();
 const note=isCsro
  ? m.system.typeMap[objective.pair[0]]+' centered, '+m.system.typeMap[objective.pair[1]]+' neighbor · shell '+objective.shell+' · discard first '+formatInt(objective.burnInSweeps)+' MC sweeps · sample every '+formatInt(objective.sampleEverySweeps)+' sweeps'
  :'This study did not request CSRO. Available traces and reports are listed below.';
 body.append(make('p',note));
 if(!hasStatus&&m.execution==='seeded_replicas')body.append(make('p','No replica-status.json was supplied. This manifest describes the study but does not confirm it ran.','warn'));
 if(m.execution==='single_job')body.append(make('p','This export uses a single job rather than the independent replica runner. See any imported run diagnostics below.'));
 const metrics=make('dl');
 if(m.execution==='seeded_replicas')metrics.append(metric('Recorded completion',rows.filter(r=>r.status==='complete').length+' / '+rows.length));
 if(isCsro){
  metrics.append(metric('Replicas included',summary.count+' / '+rows.length),metric('Mean Warren–Cowley α',summary.mean==null?'Not available':fmt(summary.mean)),metric('SD across replica means',summary.sd==null?'Not available':fmt(summary.sd)));
 }
 if(metrics.childElementCount)body.append(metrics);
 if(isCsro){
  body.append(make('p','Each completed replica with a valid trace contributes one post-burn-in mean, with equal weight. Failed, pending, and incomplete results do not enter the statistics.'));
  if(summary.count===0)body.append(make('p','No completed replica with valid CSRO samples was found. Import the whole results folder after the job runs.','warn'));
  else if(summary.count===1)body.append(make('p','At least two replica means are needed to report between-replica spread.','warn'));
 }
 const wrap=make('div',null,'batch-table');wrap.tabIndex=0;wrap.setAttribute('role','region');wrap.setAttribute('aria-label','Replica results');
 const table=make('table'),the=make('thead'),hdr=make('tr'),tb=make('tbody');
 for(const h of ['Replica','Seed','Status',...(isCsro?['Samples','Mean α']:[])]){const th=make('th',h);th.scope='col';hdr.append(th)}
 the.append(hdr);
 for(const row of rows){
  const tr=make('tr'),th=make('th',row.id);th.scope='row';
  const t=make('td',states[row.status]);if(row.status==='failed'&&row.returnCode!=null)t.append(make('small','Exit '+row.returnCode));
  if(row.note)t.append(make('small',row.note,'warn'));
  tr.append(th,make('td',row.seed==null?'—':formatInt(row.seed)),t);
  if(isCsro)tr.append(make('td',row.trace?formatInt(row.trace.rows.length):'—'),make('td',row.trace?fmt(row.trace.mean):'—'));
  tb.append(tr);
 }
 if(m.execution==='seeded_replicas'){table.append(the,tb);wrap.append(table);body.append(wrap);}
 if(isCsro&&summary.count){
  const available=rows.filter(r=>r.trace),controls=make('div',null,'batch-path-controls'),label=make('label','Inspect replica trace'),select=make('select'),fig=make('div');
  select.id='study-replica-trace';label.htmlFor=select.id;
  select.replaceChildren(...available.map(r=>new Option(r.id,r.id)));
  const paint=()=>fig.replaceChildren(plot(available.find(r=>r.id===select.value)));
  select.onchange=paint;controls.append(label,select);body.append(controls,fig);paint();
 }
 meta.textContent=JSON.stringify(m,null,2);
 $('studyOutput').hidden=false;
}
function clear(){$('studyOutput').hidden=true;$('studyContent').replaceChildren();$('studyMetadata').textContent='';}
window.SFResearchView={render,clear};
})();
