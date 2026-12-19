/* DiffusionLab interaction and viewport. All path/host geometry comes from DiffusionIO. */
(() => {
'use strict';
const $=id=>document.getElementById(id), io=window.DiffusionIO;
const canvas=$('preview'), pathControl=$('path'), status=$('status');
const pathSummary=$('path-summary'), hostSummary=$('host-summary'), views=[...document.querySelectorAll('[data-view]')];
const colors={one:'#426f9a',two:'#56897b',host:'#69859b',line:'#ae5527',tip:'#fffaf2'};
const camera={iso:[.56,.42],xy:[0,Math.PI/2],xz:[0,0],yz:[Math.PI/2,0]};
let model=null,paths=[],chosen=null,renderCache=null,angles=camera.iso.slice(),focused=false,job=0,frame=0,pointer=null,saving=false;
const node=(tag,text)=>{const el=document.createElement(tag);if(text!==undefined)el.textContent=text;return el};
function statusText(text,error=false){status.textContent=text;status.classList.toggle('error',error)}
const format=(value,digits=2)=>Number(value).toLocaleString(undefined,{maximumFractionDigits:digits});
const vec=p=>p.map(n=>Number(n).toFixed(3)).join(', ');
function detail(panel,key,value){panel.append(node('dt',key),node('dd',value))}
function resetExport(){ $('send-neb').disabled=$('export').disabled=!chosen||!model||saving||!$('images').checkValidity(); }
function updateFocus(){
 $('focus').disabled=!chosen;
 $('focus').setAttribute('aria-pressed',String(focused&&!!chosen));
}
function selectPath(){
 renderCache=null;chosen=paths.find((x,i)=>String(i)===pathControl.value)??null;
 pathSummary.replaceChildren();
 pathSummary.hidden=!chosen;updateFocus();resetExport();
 $('export-status').textContent='';
 if(chosen){
  const points=chosen.waypoints_A;
  detail(pathSummary,'Path',chosen.family??'Interstitial hop');
  if(chosen.region)detail(pathSummary,'Region',chosen.region);
  if(Number.isFinite(chosen.distance_A))detail(pathSummary,'Hop distance',format(chosen.distance_A,3)+' Å');
  if(Number.isFinite(chosen.clearance_A))detail(pathSummary,'Geometric clearance',format(chosen.clearance_A,3)+' Å');
  detail(pathSummary,'Start','('+vec(points[0])+') Å');
  detail(pathSummary,'End','('+vec(points.at(-1))+') Å');
  canvas.setAttribute('aria-label',(chosen.family??'Interstitial')+' seed path with '+points.length+' waypoints in a host of '+model.atoms.length.toLocaleString()+' atoms.');
 }else canvas.setAttribute('aria-label',model?'Atomic host; no path selected.':'Load an atomic host to preview its migration paths.');
 schedule();
}
function presentPaths(output){
 const warnings=$('warnings');warnings.replaceChildren(...(output?.warnings??[]).map(w=>node('li',String(w))));
 warnings.hidden=!warnings.childElementCount;
 paths=(output?.paths??[]).filter(({waypoints_A:p})=>Array.isArray(p)&&p.length>=2&&p.every(v=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite)));
 pathControl.replaceChildren();
 if(!paths.length){pathControl.append(new Option('No candidate hops',''));pathControl.disabled=true;}
 else{
  for(const [i,p] of paths.entries())pathControl.append(new Option(['Hop '+String(i+1),p.family??'Interstitial',p.region,Number.isFinite(p.distance_A)?format(p.distance_A,2)+' Å':null].filter(Boolean).join(' · '),String(i)));
  pathControl.disabled=false;pathControl.value='0';
 }
 $('path-count').textContent=paths.length===0?(model?'No candidate interstitial paths in this geometry.':'Load an atomic host to list candidate paths.'):
 `${paths.length.toLocaleString()} candidate ${paths.length===1?'hop':'hops'}${output?.mode?' · '+String(output.mode).replace(/[_-]+/g,' '):''}`;
 selectPath();
}
function showHost(){
 hostSummary.replaceChildren();hostSummary.hidden=!model;
 if(!model)return;
 const source={poly:'PolyLab',dislo:'DisloLab',crystal:'CrystalLab',unknown:'Manual geometry'}[model.source]??'Imported structure';
 detail(hostSummary,'Source',source);
 const info=model.metadata??{};
 const label=info.parent??info.lattice??info.crystal_structure;
 if(label)detail(hostSummary,'Crystal',String(label));
 detail(hostSummary,'Host atoms',model.atoms.length.toLocaleString());
 detail(hostSummary,'Box lengths',model.bounds.hi.map((n,i)=>format(n-model.bounds.lo[i])).join(' × ')+' Å');
 detail(hostSummary,'Periodic axes',(model.pbc??[]).map((yes,i)=>yes?['x','y','z'][i]:'').filter(Boolean).join(', ')||'None');
}
async function take(load,selectedSource){
 const revision=++job;
 model=null;paths=[];chosen=null;focused=false;saving=false;presentPaths(null);showHost();
 statusText('Loading the host and finding candidate hops…');
 try{
  const next=await load();
  if(revision!==job)return;
  if(!next?.atoms?.length)throw Error('No atomic host is available. Load a configuration or choose a LAMMPS data file.');
  model=next;showHost();schedule();
  let output;
  try{output=await io.generate(next,{mechanism:'interstitial'});}
  catch(error){if(revision!==job)return;presentPaths({warnings:[error.message]});statusText('Host loaded; path generation was not available for this geometry.',true);return;}
  if(revision!==job)return;
  presentPaths(output);
  statusText(selectedSource==='manual'?'Manual host loaded. The active configuration was not changed.':
    selectedSource==='handoff'?'Host loaded from the builder without changing the active configuration.':
      'Active host loaded without changing the saved configuration.');
 }catch(error){
  if(revision!==job)return;
  statusText(error.message||'The host could not be read.',true);
 }
}
async function loadManual(files){
 if(!files.length)return;
 await take(async()=>{
  const list=[...files], dat=list.filter(f=>/\.(?:data|lmp)$/i.test(f.name)), json=list.filter(f=>/\.json$/i.test(f.name));
  if(dat.length!==1||json.length>1)throw Error('Choose one .data or .lmp file and, optionally, one configuration JSON.');
  const meta=json.length?JSON.parse(await json[0].text()):{};
  return io.parse(await dat[0].text(),meta,'Manual import');
 },'manual');
}
function loadActive(){
 return take(async()=>{
  if(!window.DLStore)throw Error('Active configuration storage is unavailable. Import a data file instead.');
  const p=await DLStore.get();
  if(!p?.data)throw Error('No active configuration. Build a host first, or import a LAMMPS data file.');
  return io.readProject(p);
 },'active');
}
async function loadInitial(){
 if(new URLSearchParams(location.search).get('handoff')==='1'&&window.DLStore?.getDiffusion){
   const revision=job;
   const p=await DLStore.getDiffusion().catch(()=>null);
   if(revision!==job)return;
   if(p?.data)return take(()=>io.readProject(p),'handoff');
 }
 return loadActive();
}
function schedule(){if(frame)cancelAnimationFrame(frame);frame=requestAnimationFrame(draw);}
function draw(){
 frame=0;
 const ctx=canvas.getContext('2d');
 if(!ctx)return;
 const rect=canvas.getBoundingClientRect(), w=rect.width,h=rect.height;
 if(w<1||h<1)return;
 const dpr=Math.min(devicePixelRatio||1,2);
 const bw=Math.round(w*dpr),bh=Math.round(h*dpr);
 if(canvas.width!==bw||canvas.height!==bh){canvas.width=bw;canvas.height=bh}
 ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
 if(!model){
  ctx.fillStyle='#526477';ctx.textAlign='center';ctx.font='14px system-ui';
  ctx.fillText('Load a host to preview atomic coordinates.',w/2,h/2,Math.max(10,w-26));return;
 }
 const lo=model.bounds.lo,hi=model.bounds.hi,len=hi.map((v,i)=>v-lo[i]);
 const points=chosen?.waypoints_A??[], local=focused&&points.length>=2;
 const ctr=local?points.reduce((sum,p)=>sum.map((v,i)=>v+p[i]/points.length),[0,0,0]):hi.map((v,i)=>(v+lo[i])/2);
 const [a,b]=angles,sa=Math.sin(a),ca=Math.cos(a),sb=Math.sin(b),cb=Math.cos(b);
 const project=([xx,yy,zz])=>{
  const x=xx-ctr[0],y=yy-ctr[1],z=zz-ctr[2];
  const t=-x*sa+y*ca;
  return [x*ca+y*sa,t*sb+z*cb,t*cb-z*sb];
 };
 const corners=[];
 for(const x of [lo[0],hi[0]])for(const y of [lo[1],hi[1]])for(const z of [lo[2],hi[2]])corners.push(project([x,y,z]));
 const ppath=points.map(project);
 const cloud=local?ppath:[...corners,...ppath];
 const near=Math.max(4,Math.max(...points.map(p=>Math.hypot(...p.map((n,i)=>n-ctr[i]))),0)+3);
 const range=j=>Math.max(local?near:0.1,...cloud.map(p=>Math.abs(p[j])));
 const scale=Math.min((w-44)/(2*range(0)),(h-48)/(2*range(1)));
 const xy=p=>[w/2+p[0]*scale,h/2-p[1]*scale];
 const line=(path)=>{
  ctx.beginPath();path.map(xy).forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.stroke();
 };
 if(!local){
  ctx.strokeStyle='#a7b6c5';ctx.lineWidth=1;
  for(let i=0;i<8;i++)for(const bit of [1,2,4]){const j=i^bit;if(i<j)line([corners[i],corners[j]]);}
 }
 if(!renderCache){
 const sample=[],stride=Math.ceil(model.atoms.length/9000);
 for(let i=0;i<model.atoms.length;i+=local?1:stride){
  const atom=model.atoms[i], p=[atom.x,atom.y,atom.z];
  if(local){
   for(let j=0;j<3;j++)if(model.pbc?.[j])p[j]+=len[j]*Math.round((ctr[j]-p[j])/len[j]);
   if(p.some((v,j)=>Math.abs(v-ctr[j])>near*1.8))continue;
  }
  sample.push({p,grain:atom.grain});
  if(sample.length>=12000)break;
 }
 renderCache=sample;
 }
 const cloudAtoms=renderCache.map(({p,grain})=>({p:project(p),grain}));
 cloudAtoms.sort((x,y)=>y.p[2]-x.p[2]);
 const radius=Math.max(1,Math.min(4,scale*(model.latticeParameter||3.5)*.16));
 ctx.globalAlpha=.64;
 for(const {p,grain} of cloudAtoms){
  const [x,y]=xy(p);if(x< -radius||x>w+radius||y< -radius||y>h+radius)continue;
  ctx.fillStyle=grain===1?colors.one:grain===2?colors.two:colors.host;
  ctx.beginPath();ctx.arc(x,y,radius,0,2*Math.PI);ctx.fill();
 }
 ctx.globalAlpha=1;
 if(ppath.length){
  ctx.strokeStyle='#fdf8ef';ctx.lineWidth=6;line(ppath);
  ctx.strokeStyle=colors.line;ctx.lineWidth=3;line(ppath);
  for(const [i,p] of ppath.entries()){
   const [x,y]=xy(p),isEnd=(i===0||i===ppath.length-1);
   ctx.fillStyle=isEnd?colors.tip:colors.line;
   ctx.beginPath();ctx.arc(x,y,isEnd?6:4.5,0,2*Math.PI);ctx.fill();ctx.stroke();
   if(isEnd){ctx.fillStyle='#7e3f20';ctx.font='bold 12px system-ui';ctx.textAlign='left';ctx.fillText(i===0?$('probe').value+' start':'End',x+8,y-8);}
  }
 }
}
function setView(key){
 angles=camera[key].slice();
 for(const b of views)b.setAttribute('aria-pressed',String(b.dataset.view===key));schedule();
}
for(const b of views)b.onclick=()=>setView(b.dataset.view);
$('focus').onclick=()=>{focused=!focused;renderCache=null;updateFocus();schedule()};
$('reset').onclick=()=>{focused=false;renderCache=null;updateFocus();setView('iso')};
canvas.addEventListener('pointerdown',e=>{
 if(e.button!==0||!e.isPrimary)return;
 pointer={x:e.clientX,y:e.clientY,id:e.pointerId};
 canvas.setPointerCapture(e.pointerId);
});
canvas.addEventListener('pointermove',e=>{
 if(pointer?.id!==e.pointerId)return;
 for(const v of views)v.setAttribute('aria-pressed','false');
 angles=[angles[0]+(e.clientX-pointer.x)*.012,Math.max(-1.57,Math.min(1.57,angles[1]+(e.clientY-pointer.y)*.012))];
 pointer={x:e.clientX,y:e.clientY,id:e.pointerId};schedule();
});
for(const type of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(type,()=>{pointer=null});
if(window.ResizeObserver)new ResizeObserver(schedule).observe(canvas);else window.addEventListener('resize',schedule);
pathControl.onchange=selectPath;
$('images').oninput=resetExport;
$('probe').onchange=()=>{$('export-status').textContent='';schedule()};
$('export').onclick=async()=>{
 if(!chosen||!model||!$('images').reportValidity()||saving)return;
 const revision=job;
 saving=true;resetExport();
 const result=$('export-status');result.textContent='Building the seed bundle…';
 try{
  const element=$('probe').value,images=$('images').valueAsNumber;
  const blob=await io.bundle(model,chosen,{element,images});
  if(revision!==job)return;
  const href=URL.createObjectURL(blob),a=node('a');
  a.href=href;a.download='DiffusionLab-'+element+'-seed-images.zip';a.click();
  setTimeout(()=>URL.revokeObjectURL(href),3000);
  result.textContent=images+' seed images prepared; no energies have been computed.';
 }catch(error){if(revision===job)result.textContent=error.message||'The bundle could not be created.'}
 finally{if(revision===job){saving=false;resetExport()}}
};
$('send-neb').onclick=async()=>{
 if(!chosen||!model||!$('images').reportValidity()||saving)return;
 saving=true;resetExport();
 const result=$('export-status');result.textContent='Preparing NEB in Simulation Designer…';
 try{
  const files=Object.fromEntries(io.encode(model,chosen,{element:$('probe').value,images:$('images').valueAsNumber}));
  const seed=JSON.parse(files['path.json']);
  const id=globalThis.crypto?.randomUUID?.()??('neb-'+Date.now()+'-'+Math.random().toString(36).slice(2));
  const metadata={count:seed.number_of_host_atoms+1,pbc:seed.pbc,lammps_boundary:seed.lammps_boundary,
   parent:seed.parent,diffusion_seed:seed,geometry:seed.region==='grain-boundary'?'bicrystal':null};
  await DLStore.putNEB({schema_version:1,id,data:new File([files['configuration/start.data']],'diffusion-seed.data'),
   metadata,configuration_origin:'DiffusionLab · '+seed.family+' · '+seed.path_id});
  location.href='../simulation/index.html?neb='+encodeURIComponent(id);
 }catch(err){result.textContent=err.message;}
 finally{saving=false;resetExport();}
};
$('active').onclick=()=>loadActive();
$('host-files').onchange=e=>loadManual(e.target.files);
presentPaths(null);
if(io)loadInitial();else{statusText('DiffusionLab geometry scripts could not load. Reload the page and try again.',true);$('active').disabled=true;$('host-files').disabled=true}
})();
