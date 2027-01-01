/* Rendering for supported custom-run result sets. No uploads, computation, or persistence. */
(() => {
'use strict';
const A=window.SFPlotAxes;
const $=id=>document.getElementById(id), NS='http://www.w3.org/2000/svg';
const make=(tag,text)=>{const n=document.createElement(tag);if(text!=null)n.textContent=text;return n;};
const fmt=(n,digits=6)=>new Intl.NumberFormat(undefined,{maximumSignificantDigits:digits}).format(n);
let sets=[],version=0;
function clear(){SFReplicaView.clear();version++;sets=[];$('customOutput').hidden=true;$('caseContent').replaceChildren();}
function display(available){
 sets=available;const input=$('resultCase');input.replaceChildren(...sets.map((s,i)=>new Option(s.title,String(i))));
 $('customOutput').hidden=false;$('casePicker').hidden=sets.length<2;
 return select();
}
function box(metrics){
 const dl=make('dl');
 for(const [key,value] of metrics){const d=make('div');d.append(make('dt',key),make('dd',value));dl.append(d);}
 return dl;
}
function series(points){
 if(points.length<500)return points;
 const stride=Math.ceil(points.length/500),res=[];
 for(let a=0;a<points.length;a+=stride){
  let min=a,max=a,end=Math.min(points.length,a+stride);
  for(let i=a+1;i<end;i++){if(points[i].y<points[min].y)min=i;if(points[i].y>points[max].y)max=i;}
  for(const i of [...new Set([a,min,max,end-1])].sort((x,y)=>x-y))res.push(points[i]);
 }
 return res;
}
function chart(r,relative=false){
 const isNeb=r.type==='neb', full=r.points,ref=relative?full[0].y:0;
 const fig=make('figure'), xLabel=r.xLabel??(isNeb?'Normalized reaction coordinate':'Attempted MC moves');
 const yLabel=relative?'Change in '+r.symbol+' from first sample (eV)':r.yLabel;
 const heading=yLabel+' vs. '+xLabel.toLowerCase();
 fig.append(make('figcaption',heading));
 const el=(tag,attrs={},label)=>{const n=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(label!=null)n.textContent=label;return n;};
 let low=full[0].y-ref,high=low,xmin=Infinity,xmax=-Infinity;
 if(Number.isFinite(r.target)){low=Math.min(low,r.target);high=Math.max(high,r.target);}
 for(const p of full){low=Math.min(low,p.y-ref);high=Math.max(high,p.y-ref);xmin=Math.min(xmin,p.x);xmax=Math.max(xmax,p.x);}
 const integerY=r.type==='occupancy';
 const ya=A.axis(low,high,{bounds:A.unitBounds(r.unit),includeZero:relative||isNeb,integer:integerY,nonnegative:integerY});
 const xa=A.axis(xmin,xmax,{bounds:isNeb?[0,1]:null,integer:A.countAxis(xLabel),nonnegative:!isNeb});
 const g=A.layout(xa,ya,yLabel,xLabel),{W,H,left:a,right:b,px,py:scaleY}=g,py=y=>scaleY(y-ref);
 const svg=el('svg',{viewBox:'0 0 '+W+' '+H,class:'analysis-plot sf-scientific-plot',role:'img','aria-label':heading,xmlns:NS,style:'min-width:400px'});
 A.axes(svg,xa,ya,g,{xLabel,yLabel});
 if(Number.isFinite(r.target))svg.append(el('line',{class:'target',x1:a,x2:b,y1:py(r.target),y2:py(r.target)}));
 const points=series(full);
 const xy=(x,y)=>px(x).toFixed(2)+','+py(y).toFixed(2);
 const line=points.map((p,i)=>r.step&&i?xy(p.x,points[i-1].y)+' '+xy(p.x,p.y):xy(p.x,p.y)).join(' ');
 svg.append(el('polyline',{class:'trace',points:line,'stroke-linejoin':'round'}));
 if(isNeb||points.length===1)for(const p of points){
  const cx=px(p.x),cy=py(p.y);
  const dot=p.climbing?el('path',{class:'climber',d:`M${cx} ${cy-6}L${cx+6} ${cy}L${cx} ${cy+6}L${cx-6} ${cy}Z`}):
    el('circle',{class:'plot-dot',cx,cy,r:3.4});
  const n=p.image?'Image '+p.image:(r.xLabel?'Evaluation ':'Attempt ')+p.x;
  dot.append(el('title',{},n+': '+fmt(p.y-ref)+' '+(r.unit??'eV')+(p.climbing?' (climbing image)':'')));svg.append(dot);
 }
 fig.append(svg);
 if(Number.isFinite(r.target))fig.append(make('p','Dashed line: target '+fmt(r.target)+' at.%.'));
 if(isNeb&&r.climber!=null)fig.append(make('p','Diamond: climbing image '+r.climber+'. Lines connect sampled images; no interpolation or extra barrier is inferred.'));
 return fig;
}
function choice(id,text,options,value){
 const controls=make('div');controls.className='batch-path-controls';
 const label=make('label',text);label.htmlFor=id;
 const select=make('select');select.id=id;
 select.replaceChildren(...options.map(([name,k])=>new Option(name,String(k))));select.value=String(value);
 controls.append(label,select);
 return {controls,select};
}
function resultTable(label,columns,rows){
 const wrap=make('div');wrap.className='batch-table';wrap.tabIndex=0;
 wrap.setAttribute('role','region');wrap.setAttribute('aria-label',label);
 const table=make('table'),head=make('thead'),hdr=make('tr'),body=make('tbody');
 for(const col of columns){const th=make('th',col);th.scope='col';hdr.append(th);}
 for(const values of rows){
  const row=make('tr');
  for(const [i,value] of values.entries()){const cell=make(i===0?'th':'td',value);if(i===0)cell.scope='row';row.append(cell);}
  body.append(row);
 }
 head.append(hdr);table.append(head,body);wrap.append(table);return wrap;
}
const at=f=>fmt(f*100)+' at.%',pp=f=>(f>0?'+':'')+fmt(f*100)+' pp';
const named=(label,ref)=>label+(ref?' (reference)':'');
function renderComposition(r,into){
 const c=r.composition;
 const {controls,select}=choice('sgc-species','Plot species',c.species.map(s=>[named(s.label,s.type===c.reference),s.type]),
  c.species.find(s=>s.type!==c.reference).type);
 const plot=make('div');
 const paint=()=>{
  const s=c.species.find(sp=>sp.type===Number(select.value));
  plot.replaceChildren(chart({type:'composition',yLabel:s.label+' composition (at.%)',unit:'at.%',step:true,
    points:SFCustomResults.compositionPoints(c,s.type,r.attempts)}));
 };
 select.onchange=paint;paint();
 into.append(make('h3','SGC-MC composition'),make('p','Fractions are relative to the '+fmt(c.activeCount,12)+
  ' active atoms and exclude spectator types. Attempt 0 is the initial state; rejected moves leave composition unchanged.'),
  resultTable('SGC-MC species summary',['Species','Initial','Last recorded','Δμ (eV)'],c.species.map(s=>[
   named(s.label,s.type===c.reference),at(s.initial/c.activeCount),at(s.changes.at(-1).count/c.activeCount),fmt(s.deltaMu)
  ])),controls,plot);
}
const calibrationText={converged:'Converged as recorded',budget_exhausted:'Evaluation budget exhausted',
 insufficient_sampling:'Insufficient sampling',sampling_failed:'Sampling failed',stalled:'Calibration stalled'};
function renderCalibration(r,into){
 const status=make('p',calibrationText[r.status]+(r.reason?'. '+r.reason:'.'));
 status.className=r.status==='converged'?'result-pass':'warn';
 into.append(status);
 if(r.frozenBulk)into.append(make('p','This calibration applies to the imported model’s fixed-volume bulk cell with frozen atomic positions.'));
 into.append(box([['Temperature',fmt(r.temperature)+' K'],['Active atoms',fmt(r.activeCount,12)],
  ['Composition tolerance','±'+fmt(r.tolerance*100)+' pp'],['Evaluations',fmt(r.records.length,12)]]),
  make('p','Δμ is relative to the reference species. Achieved values are sampled means of the active atoms, not final snapshots. pp = percentage points.'));
 const {controls,select}=choice('calibration-evaluation','Evaluation',r.records.map((rec,i)=>[
  'Evaluation '+rec.iteration+(i===r.bestIndex?(r.status==='converged'?' (confirmed)':' (best observed)'):'')+
   (rec.status==='sampled'?'':' (no sampled mean)'),i]),r.bestIndex??r.records.length-1);
 const details=make('div');
 const update=()=>{
  const rec=r.records[Number(select.value)];
  const info=rec.status==='sampled'?(rec.qualified?
    'Met the per-species tolerance at this evaluation. Confirmations: '+rec.confirmations+' of '+r.required+'.':
    'This evaluation did not qualify for convergence.'):
   'No achieved composition was available for this evaluation.'+(rec.error?' '+rec.error:'');
  details.replaceChildren(make('p',info),resultTable('Target and achieved composition',
   ['Species','Target','Achieved mean','Error (pp)','Uncertainty (pp)','Δμ (eV)'],
   r.species.map((s,j)=>[named(s.label,s.reference),at(s.target),rec.mean?at(rec.mean[j]):'—',
    rec.mean?pp(rec.mean[j]-s.target):'—',rec.band?'±'+fmt(rec.band[j]*100):'—',fmt(rec.dm[j])])
  ));
 };
 select.onchange=update;update();
 into.append(controls,details);
 if(r.status!=='converged')into.append(make('p','Any displayed Δμ values are trial settings, not a calibrated result.'));
 into.append(make('p','Uncertainty is the calibration’s reported half-width. Convergence also requires independent confirmations at the same Δμ.'));
 const sampled=r.records.filter(rec=>rec.status==='sampled');
 if(sampled.length){
  const p=choice('calibration-species','Plot species',r.species.map((s,j)=>[named(s.label,s.reference),j]),
   r.species.findIndex(s=>!s.reference)),plot=make('div');
  const draw=()=>{
   const j=Number(p.select.value),s=r.species[j];
   plot.replaceChildren(chart({type:'calibration',xLabel:'Calibration evaluation',yLabel:s.label+' mean composition (at.%)',
    unit:'at.%',target:100*s.target,points:sampled.map(rec=>({x:rec.iteration,y:100*rec.mean[j]}))}));
  };
  p.select.onchange=draw;draw();into.append(p.controls,plot);
 }
}
function renderMC(r,into,dataset){
 const headline=make('p',r.statusSummary||'Loaded the available MC samples.');headline.className=r.confirmed?'result-pass':'';
 const metrics=[['Last attempted move',fmt(r.attempts,14)],['Accepted in imported trace',fmt(r.accepted,14)],
  ['Last '+r.symbol,fmt(r.points.at(-1).y,9)+' eV']];
 if(r.excluded)metrics.push(['Site exclusions',fmt(r.excluded,14)]);
 if(r.kernels)metrics.push(['SGC accepted / attempts',r.kernels.trans+' / '+r.kernels.sgc],
    ['GC insertions / deletions',r.kernels.insert+' / '+r.kernels.del],['GC attempts',fmt(r.kernels.gc,14)]);
 if(Number.isFinite(r.temperature))metrics.push(['Temperature',fmt(r.temperature)+' K']);
 if(r.stage!=null)metrics.push(['Stage',String(r.stage)]);
 if(r.gcSampling)metrics.push(['GC sampling',r.gcSampling==='relaxation-assisted'?'Relaxation-assisted (approximate)':'Static']);
 if(r.gcReference){const ref=r.gcReference;metrics.push(['Bulk insertion energy',fmt(ref.E0_eV,8)+' eV'],['Effective μ',fmt(ref.mu_eV,8)+' eV'],['Bulk reference target',fmt(ref.concentration,8)+' '+ref.unit]);}

 const toggle=make('input');toggle.type='checkbox';toggle.id='relative-energy';
 const label=make('label');label.className='chart-control';label.append(toggle,document.createTextNode(' Show change from first sample'));
 const plot=make('div');const paint=()=>plot.replaceChildren(chart(r,toggle.checked));toggle.onchange=paint;paint();
 into.append(headline,box(metrics),label,plot,make('p',r.note+' A trace is a sampling diagnostic, not a free energy or proof of equilibration.'));
 if(r.exactHistory&&r.confirmed){const h=window.SFReplicaView.tools.tile("Simulation Statistics & Health","Correlated sampling from verified states","♥","#b58a38");into.append(h.d);window.SFStatisticsView.mc(h.body,[{id:"Run",result:r.exactHistory}]);}
 if(r.composition)renderComposition(r,into);
 if(r.occupancy)into.append(make('h3','Interstitial occupancy'),chart({type:'occupancy',
  yLabel:r.interstitial+' occupancy (atoms)',symbol:'N',unit:'atoms',step:true,points:r.occupancy}));
 const summary=r.exactHistory?.summary??r.csroSummary;
 if(r.confirmed&&summary?.csro_recording){
  const row={id:'Run',eligible:true,result:{summary},source:dataset.g};
  window.SFReplicaView.tools.csroPanel({g:{stage:summary.id},system:{},rows:[row]},[row],into);
 }
}
function download(file){
 const url=URL.createObjectURL(file),a=make('a');a.href=url;a.download=file.name;document.body.append(a);a.click();a.remove();
 setTimeout(()=>URL.revokeObjectURL(url),1000);
}
function renderNEB(r,dataset,into){
 const metrics=[['Forward barrier',r.confirmed?fmt(r.forward)+' eV':'Withheld'],['Reverse barrier',r.confirmed?fmt(r.reverse)+' eV':'Withheld'],
  ['Images',String(r.points.length)],['Climbing image',r.climber==null?'Not identified':String(r.climber)]];
 if(r.tol!=null)metrics.push(['Requested tolerance',fmt(r.tol)+' eV/Å'],['Standard band max force',fmt(r.standard)+' eV/Å'],['Climbing band max force',fmt(r.climb)+' eV/Å'],
  ['Standard / climbing iterations',fmt(r.regularSteps,12)+' / '+fmt(r.climbingSteps,12)]);
 if(r.path)metrics.push(['Path',String(r.path)]);
 const message=make('p',r.confirmed?'Both NEB phases met the requested tolerance and the report passed its path checks.':'Candidate profile only. No verified barrier is reported.');
 message.className=r.confirmed?'result-pass':'warn';
 into.append(message,box(metrics));
 if(r.warnings.length){const ul=make('ul');ul.className='warn';for(const w of r.warnings)ul.append(make('li',w));into.append(ul);}
 into.append(chart(r));
 const wrap=make('details');wrap.className='image-table';
 wrap.append(make('summary','Image energies and saved structures'));
 const table=make('table'),head=make('thead'),thRow=make('tr');
 for(const col of ['Image','Coordinate','ΔE (eV)','Structure']){const th=make('th',col);th.scope='col';thRow.append(th);}
 head.append(thRow);table.append(head);const body=make('tbody');
 for(const p of r.points){
  const tr=make('tr'),td=make('td'), file=dataset.g.get('neb_image_'+p.image+'.data');
  if(file instanceof Blob){const button=make('button','Save');button.type='button';button.setAttribute('aria-label','Save image '+p.image+' structure');button.onclick=()=>download(file);td.append(button);}
  else td.textContent='Not imported';
  tr.append(make('td',String(p.image)+(p.climbing?' ◆':'')),make('td',fmt(p.x,5)),make('td',fmt(p.y)),td);body.append(tr);
 }
 table.append(body);wrap.append(table);into.append(wrap);
 into.append(make('p','The profile is potential energy along the sampled path, not a free-energy barrier or a diffusion coefficient.'));
}
const batchStatus={converged:'Converged',candidate:'No verified barrier',pending:'Pending',running:'In progress',
 failed:'Execution failed',missing:'Profile missing',invalid:'Invalid profile'};
function renderBatch(entries,into){
 const converged=entries.filter(e=>e.status==='converged').length;
 into.append(make('h3',entries.length+' NEB '+(entries.length===1?'path':'paths')),
  box([['Converged',String(converged)],['Without a verified barrier',String(entries.length-converged)]]));
 const hint=make('p','Choose a path to see its energy profile, convergence details, and available image structures. Barriers are only shown for verified results.');
 into.append(hint);
 const wrap=make('div');wrap.className='batch-table';
 const table=make('table'),head=make('thead'),hdr=make('tr'),body=make('tbody');
 for(const col of ['Path','Status','Forward (eV)','Reverse (eV)']){
  const th=make('th',col);th.scope='col';hdr.append(th);
 }
 head.append(hdr);table.append(head,body);wrap.append(table);into.append(wrap);
 const detail=make('div');detail.className='batch-path-detail';detail.setAttribute('role','region');detail.setAttribute('aria-label','Selected NEB path');
 const detailPicker=make('select');detailPicker.id='batch-path-picker';
 detailPicker.replaceChildren(...entries.map(({path},i)=>new Option(path.label,String(i))));
 const batchControls=make('div');batchControls.className='batch-path-controls';
 const quickLabel=make('label','Jump to a path');quickLabel.htmlFor=detailPicker.id;
 const back=make('button','Back to path table');back.type='button';back.className='path-button';
 const pathContent=make('div');
 batchControls.append(quickLabel,detailPicker,back);detail.append(batchControls,pathContent);
 const buttons=[];
 back.onclick=()=>buttons[Number(detailPicker.value)]?.focus();
 const selectPath=(i)=>{
  const {path,result,status,message}=entries[i];
  buttons.forEach((button,j)=>button.setAttribute('aria-pressed',String(j===i)));
  const title=make('h3',path.label);title.tabIndex=-1;
  detailPicker.value=String(i);
  pathContent.replaceChildren(title);
  const statusText=make('p',batchStatus[status]+(message?' · '+message:''));
  statusText.className=status==='converged'?'result-pass':status==='pending'||status==='running'?'':'warn';
  pathContent.append(statusText);
  if(result)renderNEB(result,path,pathContent);
  return title;
 };
 for(const [i,{path,result,status}] of entries.entries()){
  const tr=make('tr'),td=make('td');
  const button=make('button',path.label);button.type='button';button.className='path-button';
  button.onclick=()=>selectPath(i).focus();
  td.append(button);buttons.push(button);
  const accepted=status==='converged'&&result?.confirmed;
  const statusCell=make('td',batchStatus[status]);
  if(status==='converged')statusCell.className='result-pass';
  tr.append(td,statusCell,make('td',accepted?fmt(result.forward):'—'),make('td',accepted?fmt(result.reverse):'—'));
  body.append(tr);
 }
 detailPicker.onchange=()=>selectPath(Number(detailPicker.value));
 into.append(detail);selectPath(Math.max(0,entries.findIndex(e=>e.result)));
}
async function select(){
 const d=sets[Number($('resultCase').value)], u=++version, target=$('caseContent');
 if(!d)return;
 SFReplicaView.clear();
 $('customTitle').textContent=d.kind==='md'?'Molecular dynamics results':d.kind==='sgc-dashboard'?'SGC-MC study':d.kind==='gc-dashboard'?'GC-MC study':d.kind==='canonical-dashboard'?'Simulation dashboard':d.kind==='neb-batch'?'NEB batch results':d.kind==='neb'?'NEB results':d.kind==='calibration'?'SGC-MC calibration results':'Monte Carlo results';
 target.replaceChildren(make('p','Reading this result set…'));
 try{
  if(d.kind==='md'){target.replaceChildren();await SFMDView.render(d,target,()=>u===version);return;}
  if(d.kind==='gc-dashboard'){target.replaceChildren();await SFGCView.render(d,target,()=>u===version);return;}
  if(d.kind==='sgc-dashboard'){target.replaceChildren();await SFSGCView.render(d,target,()=>u===version);return;}
  if(d.kind==='canonical-dashboard'){
   const data=await SFReplicaResults.read(d);if(u!==version)return;
   target.replaceChildren();SFReplicaView.render(data,target);window.SFKnowledge?.saveQuiet(window.SFKnowledge.canonicalMC(data));return;
  }
  if(d.kind==='neb-batch'){
   const results=await Promise.all(d.paths.map(SFCustomResults.readBatchPath));
   if(u!==version)return;
   const overview=make('div');target.replaceChildren(overview);
   renderBatch(results,overview);for(const item of results)if(item.status==='converged')window.SFKnowledge?.saveQuiet(window.SFKnowledge.neb(item.result,d.knowledgeMetadata,item.path.id));
   return;
  }
  const r=await SFCustomResults.read(d);
  if(u!==version)return;
  const overview=make('div');overview.append(make('h3',r.label));target.replaceChildren(overview);
  if(r.type==='neb'){renderNEB(r,d,overview);window.SFKnowledge?.saveQuiet(window.SFKnowledge.neb(r,d.knowledgeMetadata));}else if(r.type==='calibration')renderCalibration(r,overview);else {renderMC(r,overview,d);if(r.gcReference&&window.SFKnowledge?.gcReference)window.SFKnowledge.saveQuiet(window.SFKnowledge.gcReference(r,d.knowledgeMetadata,d.folder));}
 }catch(error){
  if(u!==version)return;
  const n=make('p',error.message);n.className='error';target.replaceChildren(n);
 }
}
$('resultCase').onchange=select;
window.SFCustomView={clear,display};
})();




