/* Shared navigation and draft persistence. Drafts are separate from compiled artifacts. */
window.SF = (()=>{
 const root=new URL('.',document.currentScript.src), requested=new URLSearchParams(location.search).get('qs'), guided=requested!==null, neb=guided?null:new URLSearchParams(location.search).get('neb'), key='SimsForge:'+root.pathname+(guided?':quickstart:'+requested:neb!==null?':neb:'+neb:''), page=location.pathname.includes('/builder/')?'builder':location.pathname.includes('/standard/')?'standard':location.pathname.includes('/slablab/')?'slablab':location.pathname.includes('/simulation/')?'simulation':location.pathname.includes('/jobs/')?'jobs':'home';
 const quickStart=(()=>{if(!guided)return null;try{
   const project=JSON.parse(localStorage.getItem('simsforge:quickstart:'+requested));
   if(!project||project.projectId!==requested||!window.QuickStart||QuickStart.validateProject(project).length)return null;
   return project;
 }catch{return null}})();
 function href(p){const target=new URL(p==='home'?(guided?'quickstart/index.html':'index.html'):p+'/index.html',root);if(guided)target.searchParams.set('qs',requested);else if(neb!==null&&['simulation','jobs'].includes(p))target.searchParams.set('neb',neb);return target.href}
 if(neb!==null)for(const a of document.querySelectorAll('.job-next'))a.href=href('jobs');
 if(guided){
  for(const a of document.querySelectorAll('a[href]')){
   const path=new URL(a.href,location.href);
   if(path.origin!==root.origin)continue;
   const relative=path.pathname.slice(root.pathname.length);
   const match=relative.match(/^(?:(standard|simulation|jobs|builder|slablab)\/)?index\.html$/);
   if(!path.pathname.startsWith(root.pathname)||!match)continue;
   if(['builder','slablab'].includes(match[1])){a.hidden=true;continue}
   a.href=href(match[1]||'home');
   if(!match[1]){if(a.classList.contains('sf-brand'))a.setAttribute('aria-label','simsForge · Quick Start project');else a.textContent='← Quick Start project';}
  }
 }
 const read=k=>{try{return JSON.parse(localStorage.getItem(key+':'+k))}catch(e){return null}}, write=(k,v)=>localStorage.setItem(key+':'+k,JSON.stringify(v));
 const fields=(scope=document)=>Array.from(scope.querySelectorAll('input:not([type=file]),select,textarea')).map(x=>({id:x.id,value:x.value,checked:x.checked}));
 function apply(scope,values){Array.from(scope.querySelectorAll('input:not([type=file]),select,textarea')).forEach((x,i)=>{let v=x.id?values.find(y=>y.id===x.id):values[i];if(v){x.value=v.value;if(['checkbox','radio'].includes(x.type))x.checked=v.checked}})}
 let save=()=>{},busy=false; const nav=document.createElement('nav');nav.className='sf-nav';nav.setAttribute('aria-label','Project workflow'); const status=document.createElement('small');
 function draw(){nav.replaceChildren();let h=document.createElement('strong');h.textContent='Project workflow';nav.append(h);let lab=guided?'standard':neb!==null?'diffusion':read('lab')||'builder';for(const [p,label] of [['home',guided?'Quick Start project':'Home'],[lab,lab==='builder'?'1 · disloLab':lab==='polylab'?'1 · polyLab':lab==='diffusion'?'1 · diffusionLab':lab==='slablab'?'1 · slabLab':'1 · crystalLab'],['simulation','2 · Simulation Designer'],['jobs','3 · Job Builder']]){let a=document.createElement('a');a.href=href(p);a.textContent=label+(p==='jobs'&&read('stale')?' · Review':'');if(p===page)a.setAttribute('aria-current','page');nav.append(a)}nav.append(status);status.textContent=guided&&!quickStart?'Quick Start project unavailable':read('stale')?'Recompile required':guided?'Guided project':'Local project';}
 function progress(values){if(!quickStart)return;const k='simsforge:quickstart-progress:'+requested;let previous={};try{previous=JSON.parse(localStorage.getItem(k))||{}}catch{}localStorage.setItem(k,JSON.stringify({...previous,...values}));}
 function dirty(){write('stale',true);progress({compiled:false,packaged:false,analyzed:false,exportId:null});draw()}
 function pending(){write('pendingGeometry',true);dirty();progress({geometry:false})}
 function setup(fn){save=fn;document.addEventListener('input',persist);document.addEventListener('change',persist);document.addEventListener('click',e=>{if(e.target.closest('button'))queueMicrotask(persist)});window.addEventListener('pagehide',()=>{try{save()}catch(e){}})}
 function persist(){if(busy)return;try{let r=save();if(r?.catch)r.catch(e=>status.textContent='Save failed: '+e.message)}catch(e){status.textContent='Save failed: '+e.message}}
 document.addEventListener('click',async e=>{let a=e.target.closest('.sf-nav a');if(!a)return;e.preventDefault();if(busy)return;busy=true;try{await save();location.href=a.href}catch(err){status.textContent='Save failed: '+err.message;busy=false}});
 if(['builder','standard','slablab'].includes(page)&&(!guided||page==='standard'))write('lab',page);document.body.prepend(nav);let css=document.createElement('style');css.textContent='.sf-nav{position:fixed;left:12px;top:90px;width:174px;padding:12px;background:#fff;border:1px solid #dbe2e9;border-radius:10px;z-index:100;display:grid;gap:8px;color:#263b50;font:14px system-ui}.sf-nav a{display:block;padding:8px;color:#526477;text-decoration:none;border-radius:6px}.sf-nav a[aria-current]{background:#e3edf5;color:#245b78;font-weight:700}.sf-nav small{color:#526477}@media(min-width:1100px){body{padding-left:195px!important}}@media(max-width:1099px){.sf-nav{position:relative;top:auto;left:auto;width:auto;margin:8px;display:flex;flex-wrap:wrap;align-items:center}}';document.head.append(css);draw();
 return {read,write,fields,apply,setup,dirty,pending,draw,page,guided,neb,quickStart,href,progress,clean(){write('stale',false);draw()},stale:()=>!!read('stale'),async transfer(p){if(guided&&!quickStart)throw Error('Return to Quick Start and open an available guided project.');let old=await DLStore.get();await DLStore.put({...old,...p,id:old?.id||p.id,compiled:null,geometryChanged:true,configuration_origin:page==='builder'?'disloLab configuration':page==='slablab'?'slabLab configuration':'crystalLab configuration'});write('pendingGeometry',false);dirty();progress({geometry:true})}};
})();
