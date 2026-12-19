/* Rendering for supported custom-run result sets. No uploads, computation, or persistence. */
(() => {
'use strict';
const $=id=>document.getElementById(id), NS='http://www.w3.org/2000/svg';
const make=(tag,text)=>{const n=document.createElement(tag);if(text!=null)n.textContent=text;return n;};
const fmt=(n,digits=6)=>new Intl.NumberFormat(undefined,{maximumSignificantDigits:digits}).format(n);
let sets=[],version=0;
function clear(){version++;sets=[];$('customOutput').hidden=true;$('caseContent').replaceChildren();}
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
 const fig=make('figure'), xLabel=isNeb?'Normalized reaction coordinate':'Attempted MC moves';
 const yLabel=relative?'Change in '+r.symbol+' from first sample (eV)':r.yLabel;
 const heading=yLabel+' vs. '+xLabel.toLowerCase();
 fig.append(make('figcaption',heading));
 const el=(tag,attrs={},label)=>{const n=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(label!=null)n.textContent=label;return n;};
 const svg=el('svg',{viewBox:'0 0 420 214',class:'analysis-plot',role:'img','aria-label':heading});
 const a=85,b=409,t=16,u=164;
 let low=full[0].y-ref,high=low;
 for(const p of full){low=Math.min(low,p.y-ref);high=Math.max(high,p.y-ref);}
 const spread=high-low,pad=spread>0?.08*spread:Math.max(0.01,.00001*Math.abs(high));
 low-=pad;high+=pad;
 const xmin=full[0].x,xmax=full.at(-1).x;
 const px=x=>xmin===xmax?(a+b)/2:a+(b-a)*(x-xmin)/(xmax-xmin),py=y=>u-(u-t)*(y-ref-low)/(high-low);
 for(let i=0;i<=4;i++){
  const tick=low+(high-low)*i/4,y=u-(u-t)*i/4;
  svg.append(el('line',{class:'plot-grid',x1:a,x2:b,y1:y,y2:y}),el('text',{x:a-6,y:y+4,'text-anchor':'end'},
    Math.abs(tick)>=1e6||Math.abs(tick)>0&&Math.abs(tick)<.0001?tick.toExponential(2):fmt(tick,7)));
 }
 svg.append(el('path',{class:'axis',d:'M'+a+' '+t+'V'+u+'H'+b,fill:'none'}));
 const xt=xmin===xmax?[xmin]:[xmin,isNeb?.25:Math.round((xmin+xmax)/2),...(isNeb?[.5,.75]:[]),xmax];
 for(const x of new Set(xt))svg.append(el('text',{x:px(x),y:u+18,'text-anchor':x===xmax&&xmin!==xmax?'end':x===xmin&&xmin!==xmax?'start':'middle'},fmt(x,isNeb?3:10)));
 svg.append(el('text',{x:(a+b)/2,y:207,'text-anchor':'middle'},xLabel));
 const points=series(full);
 const line=points.map(p=>px(p.x).toFixed(2)+','+py(p.y).toFixed(2)).join(' ');
 svg.append(el('polyline',{class:'trace',points:line,'stroke-linejoin':'round'}));
 if(isNeb||points.length===1)for(const p of points){
  const cx=px(p.x),cy=py(p.y);
  const dot=p.climbing?el('path',{class:'climber',d:`M${cx} ${cy-6}L${cx+6} ${cy}L${cx} ${cy+6}L${cx-6} ${cy}Z`}):
    el('circle',{class:'plot-dot',cx,cy,r:3.4});
  const n=p.image?'Image '+p.image:'Attempt '+p.x;
  dot.append(el('title',{},n+': '+fmt(p.y-ref)+' eV'+(p.climbing?' (climbing image)':'')));svg.append(dot);
 }
 fig.append(svg);
 if(isNeb&&r.climber!=null)fig.append(make('p','Diamond: climbing image '+r.climber+'. Lines connect sampled images; no interpolation or extra barrier is inferred.'));
 return fig;
}
function renderMC(r,into){
 const headline=make('p',r.statusSummary||'Loaded the available MC samples.');headline.className=r.confirmed?'result-pass':'';
 const metrics=[['Last attempted move',fmt(r.attempts,14)],['Accepted in imported trace',fmt(r.accepted,14)],
  ['Last '+r.symbol,fmt(r.points.at(-1).y,9)+' eV']];
 if(r.excluded)metrics.push(['Site exclusions',fmt(r.excluded,14)]);
 if(Number.isFinite(r.temperature))metrics.push(['Temperature',fmt(r.temperature)+' K']);
 if(r.stage!=null)metrics.push(['Stage',String(r.stage)]);
 const toggle=make('input');toggle.type='checkbox';toggle.id='relative-energy';
 const label=make('label');label.className='chart-control';label.append(toggle,document.createTextNode(' Show change from first sample'));
 const plot=make('div');const paint=()=>plot.replaceChildren(chart(r,toggle.checked));toggle.onchange=paint;paint();
 into.append(headline,box(metrics),label,plot,make('p',r.note+' A trace is a sampling diagnostic, not a free energy or proof of equilibration.'));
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
 $('customTitle').textContent=d.kind==='neb-batch'?'NEB batch results':d.kind==='neb'?'NEB results':'Monte Carlo results';
 target.replaceChildren(make('p','Reading this result set…'));
 try{
  if(d.kind==='neb-batch'){
   const results=await Promise.all(d.paths.map(SFCustomResults.readBatchPath));
   if(u!==version)return;
   const overview=make('div');target.replaceChildren(overview);
   renderBatch(results,overview);
   return;
  }
  const r=await SFCustomResults.read(d);
  if(u!==version)return;
  const overview=make('div');overview.append(make('h3',r.label));target.replaceChildren(overview);
  if(r.type==='neb')renderNEB(r,d,overview);else renderMC(r,overview);
 }catch(error){
  if(u!==version)return;
  const n=make('p',error.message);n.className='error';target.replaceChildren(n);
 }
}
$('resultCase').onchange=select;
window.SFCustomView={clear,display};
})();
