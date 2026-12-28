(function(root){
'use strict';
async function render(dataset,into,isCurrent=()=>true){
 const r=await root.SFMDResults.read(dataset);if(!isCurrent())return;
 const S=root.SFScientificView,{node,table,button,fmt}=S,{stage,rows}=r,last=rows.at(-1),end=last.time;
 const title=dataset.metadata?.projectStage?.stageTitle;
 if(title)node('p',title,into);
 node('h3',stage.ensemble+(stage.kind==='loading'?' mechanical loading':'')+' · Stage '+dataset.index,into);
 const status=node('p',r.complete?'Logged stage reached all planned MD steps.':'Partial or unconfirmed stage. Inspect execution logs.',into);status.className=r.complete?'result-pass':'warn';
 if(r.warning.length)node('p',r.warning.join(' '),into).className='warn';
 const metrics=node('dl',null,into);
 for(const [k,v] of [['Elapsed MD time',fmt(end)+' ps'],['Steps',r.recorded+' / '+r.expected],['Timestep',fmt(r.dt*1000)+' fs'],['Samples',rows.length],['Atoms',last.atoms??'—'],['Temperature target',r.target?(r.target[0]===r.target[1]?fmt(r.target[0]):r.target.map(x=>fmt(x)).join(' → '))+' K':'None recorded'],['Wall time',Number.isFinite(r.secs)?fmt(r.secs)+' s':'—'],['MPI ranks',r.ranks??'—'],['Throughput',Number.isFinite(r.performance)?fmt(r.performance)+' ns/day':'—'],['Dangerous neighbor builds',r.dangerous??'—']]){const d=node('div',null,metrics);node('dt',k,d);node('dd',v,d);}
 if(stage.ensemble==='NVT')node('p','NVT fixes cell volume and controls temperature, not pressure. Nonzero pressure is a physical diagnostic, not automatically a simulation failure.',into);
 if(stage.kind==='loading')node('p','Global stress is displayed as tensile-positive σ = −P. Grip displacement and local shear strain cannot be inferred solely from the global thermodynamic log.',into);
 const plots=node('div',null,into);plots.className='sf-md-grid';
 const group=(title,yLabel,keys,target=null)=>{
  const series=keys.filter(k=>rows.some(r=>Number.isFinite(r[k]))).map(k=>({name:Object.values(root.SFMDResults.fields).find(v=>v[0]===k)?.[1]||k,points:rows.map(r=>({x:r.time,y:r[k]}))}));
  if(!series.length)return;if(target)series.push({name:'Target',dashed:true,color:'#9a6b32',points:[{x:0,y:target[0]},{x:end,y:target[0]+(target[1]-target[0])*Math.min(1,r.recorded/r.expected)}]});
  S.plot(plots,{title,yLabel,series,filename:'stage-'+dataset.index+'-'+keys.join('-')+'.svg'});
 };
 group('Temperature','Temperature (K)',['temperature'],r.target);
 group('Potential energy','Energy (eV/atom)',['pe']);group('Kinetic energy','Energy (eV/atom)',['ke']);group('Total energy','Energy (eV/atom)',['total']);
 group('Hydrostatic pressure (compression positive)','Pressure (GPa)',['pressure']);
 if(stage.kind==='loading'||stage.ensemble==='NPT'){group('Normal stress (tension positive)','Stress (GPa)',['sxx','syy','szz']);group('Shear stress','Stress (GPa)',['sxy','sxz','syz']);}
 if(stage.ensemble==='NPT'){group('Cell volume','Volume (Å³)',['volume']);group('Cell lengths','Length (Å)',['lx','ly','lz']);}
 const detail=node('details',null,into);node('summary','All logged tensor and cell histories',detail);
 if(stage.kind!=='loading'&&stage.ensemble!=='NPT'){
  for(const [name,unit,keys] of [['Normal stress (tension positive)','Stress (GPa)',['sxx','syy','szz']],['Shear stress','Stress (GPa)',['sxy','sxz','syz']],['Cell volume','Volume (Å³)',['volume']],['Cell lengths','Length (Å)',['lx','ly','lz']]]){
   const before=plots.children.length;group(name,unit,keys);if(plots.children.length>before)detail.append(plots.lastElementChild);
  }
 }else detail.hidden=true;
 node('h3','Statistics for selected interval',into);
 const ctrl=node('div',null,into);ctrl.style.cssText='display:flex;gap:16px;flex-wrap:wrap;align-items:end';
 const startLabel=node('label','From (ps) ',ctrl),start=node('input',null,startLabel),endLabel=node('label','To (ps) ',ctrl),stop=node('input',null,endLabel);
 for(const e of [start,stop]){e.type='number';e.min=0;e.max=end;e.step='any';e.style.width='110px';}
 start.value=end/2;stop.value=end;
 const holder=node('div',null,into),statsKeys=Object.values(root.SFMDResults.fields).filter(([k])=>rows.some(r=>Number.isFinite(r[k])));
 function paint(){holder.replaceChildren();const a=Number(start.value),b=Number(stop.value);if(!start.value||!stop.value||a<0||b<a||b>end){node('p','Choose a valid interval within the logged stage.',holder);return;}
 const data=statsKeys.map(([k,label])=>{const v=root.SFMDResults.stats(rows,k,a,b);return v?[label,v.n,fmt(v.mean,9),fmt(v.sd),fmt(v.min),fmt(v.max),fmt(v.slope),fmt(v.delta)]:null}).filter(Boolean);
 table(holder,['Observable','Samples','Mean','Sample SD','Min','Max','Slope / ps','Last − first'],data,'Interval statistics');
 if(stage.ensemble==='NVE')node('p','For NVE, examine the total-energy slope and last-minus-first change for integration drift.',holder);
 node('p','Sample SD measures instantaneous fluctuations, not uncertainty of the mean. Samples may be correlated. The selected window does not certify equilibration.',holder);
 const fixed=r.complete&&['equilibration','dynamics','relaxation'].includes(stage.kind)&&(['NVE'].includes(stage.ensemble)||(r.target&&r.target[0]===r.target[1]))&&(stage.ensemble!=='NPT'||r.constantPressure);
 if(fixed){
  const samples=rows.filter(v=>v.time>=a&&v.time<=b),eligible=statsKeys.filter(([k])=>samples.every(v=>Number.isFinite(v[k])));
  if(eligible.length&&samples.length>1)root.SFStatisticsView.mount(holder,eligible,(key,cut)=>{
   const v=samples.slice(Math.floor(samples.length*cut/100)),dt=v[1]?.time-v[0]?.time;
   if(!(dt>0)||v.some((x,i)=>i&&Math.abs((x.time-v[i-1].time)-dt)>1e-8*Math.max(1,dt)))throw Error('Irregular thermo sampling cadence; choose a regularly sampled interval.');
   return [{id:'Run',first:v[0].time,stride:dt,values:Float64Array.from(v,x=>x[key])}];
  },{unit:'ps',method:'md',cut:0});
 }else node('p','Correlation-based equilibrium uncertainty is withheld for incomplete stages, loading, annealing, variable targets, or NPT without verified constant pressure targets.',holder);

 button(holder,'Export interval CSV',()=>S.download('md-stage-'+dataset.index+'-statistics.csv',S.csv([['Observable','Samples','Mean','Sample SD','Min','Max','Slope / ps','Last − first'],...data]),'text/csv'));
 }
 start.onchange=stop.onchange=paint;button(ctrl,'Full stage',()=>{start.value=0;stop.value=end;paint()});paint();
 button(into,'Export full MD history CSV',()=>{const keys=['step','time','atoms',...statsKeys.map(x=>x[0])];S.download('md-stage-'+dataset.index+'.csv',S.csv([['LAMMPS step','Elapsed time (ps)','Atoms',...statsKeys.map(x=>x[1])],...rows.map(r=>keys.map(k=>r[k]))]),'text/csv');});
}
root.SFMDView={render};
})(globalThis);
