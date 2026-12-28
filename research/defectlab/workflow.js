/* Shared navigation and draft persistence. Drafts are separate from compiled artifacts. */
window.SF = (()=>{
 const context=window.SFStage, root=new URL('.',document.currentScript.src), requested=new URLSearchParams(location.search).get('qs'), guided=requested!==null, neb=guided?null:new URLSearchParams(location.search).get('neb'), key=context?.requested?context.draftKey():'SimsForge:'+root.pathname+(guided?':quickstart:'+requested:neb!==null?':neb:'+neb:''), page=location.pathname.includes('/builder/')?'builder':location.pathname.includes('/standard/')?'standard':location.pathname.includes('/slablab/')?'slablab':location.pathname.includes('/energy/')?'energy':location.pathname.includes('/simulation/')?'simulation':location.pathname.includes('/jobs/')?'jobs':'home';
 const quickStart=(()=>{if(!guided)return null;try{
   const project=JSON.parse(localStorage.getItem('simsforge:quickstart:'+requested));
   if(!project||project.projectId!==requested||!window.QuickStart||QuickStart.validateProject(project).length)return null;
   return project;
 }catch{return null}})();
 function href(p){if(context?.requested)return p==='home'?context.back():context.href(p+'/index.html',{neb:['simulation','jobs'].includes(p)});const target=new URL(p==='home'?(guided?'quickstart/index.html':'index.html'):p+'/index.html',root);if(guided)target.searchParams.set('qs',requested);else if(neb!==null&&['simulation','jobs'].includes(p))target.searchParams.set('neb',neb);return target.href}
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
 const read=k=>{try{const raw=localStorage.getItem(key+':'+k);return raw===null&&context?.valid&&k===page?context.labDraft(k):JSON.parse(raw)}catch(e){return null}}, write=(k,v)=>localStorage.setItem(key+':'+k,JSON.stringify(v));
 const fields=(scope=document)=>Array.from(scope.querySelectorAll('input:not([type=file]),select,textarea')).filter(x=>!x.closest('.sf-project-chemistry')).map(x=>({id:x.id,value:x.value,checked:x.checked}));
 function apply(scope,values){Array.from(scope.querySelectorAll('input:not([type=file]),select,textarea')).filter(x=>!x.closest('.sf-project-chemistry')).forEach((x,i)=>{let v=x.id?values.find(y=>y.id===x.id):values[i];if(v){x.value=v.value;if(['checkbox','radio'].includes(x.type))x.checked=v.checked}})}
 let save=()=>{},busy=false,overviewProvider=null,savedOverview=null,overviewOpen=!(window.matchMedia?.('(max-width:1199px)').matches);
 const nav=document.createElement('nav');nav.className='sf-nav'+(['simulation','jobs'].includes(page)?' sf-nav-design':'');nav.setAttribute('aria-label','Project workflow');
 const status=document.createElement('small');status.className='sf-nav-status';
 const overview=document.createElement('details');overview.className='sf-nav-overview';overview.open=overviewOpen;
 const overviewTitle=document.createElement('summary');overviewTitle.textContent='Project overview';
 const overviewBody=document.createElement('div');overviewBody.className='sf-nav-overview-body';overview.append(overviewTitle,overviewBody);
 overview.addEventListener('toggle',()=>{overviewOpen=overview.open});
 const add=(parent,tag,text,cls)=>{const e=document.createElement(tag);if(text!=null)e.textContent=text;if(cls)e.className=cls;parent.append(e);return e};
 const number=v=>Number.isFinite(v)&&v>=0?Number(v).toLocaleString():null;
 const modeNames={known:'Known Δμ',probe:'Energy-probe sweep',guided:'Knowledge-based sweep',calibrate:'Target calibration'};
 const stageNames={energy_comparison:'Energy comparison',minimization:'Energy minimization',equilibration:'Thermal equilibration',loading:'Mechanical loading',annealing:'Thermal annealing',relaxation:'Relaxation',dynamics:'Molecular dynamics',canonical_swap:'Canonical MC',sgc_transmute:'SGC-MC',fixed_site_gcmc:'GC-MC',hybrid_c_sgc:'C + SGC-MC',hybrid_c_gcmc:'C + GC-MC',hybrid_sgc_gcmc:'SGC + GC-MC',hybrid_c_sgc_gcmc:'C + SGC + GC-MC',neb:'NEB'};
 function stageDescription(s){
  const title=stageNames[s.kind]||'Simulation stage',parts=[];
  if(s.kind==='minimization'){if(s.algorithm)parts.push(String(s.algorithm).toUpperCase());if(number(s.iterations))parts.push(number(s.iterations)+' max iterations');}
  else if(s.kind==='neb'){if(number(s.images))parts.push(number(s.images)+' images');}
  else if(['canonical_swap','sgc_transmute','fixed_site_gcmc','hybrid_c_sgc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc'].includes(s.kind)){
   const mode=s.sgcStudy?.mode;if(modeNames[mode])parts.push(modeNames[mode]);
   if(mode==='calibrate')return {title,detail:parts.join(' · ')};
   if(number(s.attempts))parts.push(number(s.attempts)+' moves');
   const temps=s.sgcStudy?.temperatures;if(modeNames[mode]&&typeof temps==='string'&&temps.trim())parts.push(temps.trim()+' K');else if(number(s.temperature_K))parts.push(number(s.temperature_K)+' K');
  }else{if(s.ensemble)parts.push(String(s.ensemble));if(number(s.duration))parts.push(number(s.duration)+' ps');if(number(s.temp))parts.push(number(s.temp)+' K');}
  return {title,detail:parts.join(' · ')};
 }
 function overviewData(p){
  const d=p?.design??{},st=d.structure,md=p?.metadata,validMeta=md&&(!st?.atom_count||md.count===st.atom_count);
  const hasMaterial=!!(st?.atom_count||md?.count&&p?.data);
  const labels=Object.values(st?.atom_types??{}).map(m=>m?.element).filter(e=>typeof e==='string'&&/^[A-Z][a-z]?$/.test(e));
  if(!labels.length&&validMeta&&md.composition&&typeof md.composition==='object')labels.push(...Object.keys(md.composition).filter(e=>/^[A-Z][a-z]?$/.test(e)));
  const chemistry=[...new Set(labels)].sort().join('–');
  const geom=validMeta?({bulk:'Bulk crystal',slab:'Surface slab',bicrystal:'Bicrystal'}[md.geometry]||(!md.geometry?'':String(md.geometry))):'';
  const shape=[validMeta?md.parent:'',geom].filter(Boolean).join(' · ');
  const manual=d.potential?.manual??{},files=Array.isArray(manual.files)?manual.files.filter(x=>typeof x==='string'):[];
  const raw=Array.isArray(d.logicalWorkflow)?d.logicalWorkflow:Array.isArray(d.protocol)?d.protocol:[];
  const sequence=[];
  for(let i=0;i<raw.length;i++){
   const s=raw[i];if(!s||s.pairRole==='md')continue;
   const item=stageDescription(s);
   if(s.pairRole==='mc'){const next=raw[i+1];item.title+=' / MD';item.detail=[item.detail,next?.pairRole==='md'?stageDescription(next).detail:'',number(s.cycles)?number(s.cycles)+' cycles':''].filter(Boolean).join(' · ');}
   sequence.push(item);
  }
  return {hasMaterial,chemistry,shape,atoms:number(st?.atom_count??(validMeta?md.count:null)),potential:files.length?files.join(', '):'',style:manual.pair_style||'',potentialValidated:!!d.potential?.commands,sequence,replicas:number(p?.studySettings?.replicas)};
 }
 function refreshOverview(){
  if(!['simulation','jobs'].includes(page))return;
  let p=savedOverview;try{if(overviewProvider)p=overviewProvider();}catch{return;}const info=overviewData(p);
  overviewBody.replaceChildren();
  const material=add(overviewBody,'section',null,'sf-nav-block');add(material,'h3','Material');
  if(info.hasMaterial){add(material,'strong',info.chemistry||'Element labels needed','sf-nav-chemistry');if(info.shape)add(material,'span',info.shape);if(info.atoms)add(material,'span',info.atoms+' atoms');}
  else add(material,'span','No configuration loaded');
  const pot=add(overviewBody,'section',null,'sf-nav-block');add(pot,'h3','Potential');
  if(info.potential){add(pot,'strong',info.potential,'sf-nav-file');add(pot,'span',[info.style,info.potentialValidated?'Commands ready':'Validation needed'].filter(Boolean).join(' · '));}
  else add(pot,'span',info.style?info.style+' · No file selected':'Not selected');
  const protocol=add(overviewBody,'section',null,'sf-nav-block');add(protocol,'h3','Simulation sequence');
  if(info.sequence.length){const list=add(protocol,'ol',null,'sf-nav-sequence');for(const item of info.sequence){const li=add(list,'li',null);add(li,'strong',item.title);if(item.detail)add(li,'span',item.detail);}}
  else add(protocol,'span','No stages configured');
  if(info.replicas)add(protocol,'span',info.replicas+' independent replica'+(info.replicas==='1'?'':'s'));
 }
 function setOverviewProvider(fn){overviewProvider=fn;refreshOverview();}
 function draw(){nav.replaceChildren();add(nav,'strong','Project workflow','sf-nav-title');let links=add(nav,'div',null,'sf-nav-links');let lab=guided?'standard':neb!==null?'diffusion':read('lab')||'builder';for(const [p,label] of [['home',context?.requested?'Research project':guided?'Quick Start project':'Home'],[lab,lab==='builder'?'1 · disloLab':lab==='polylab'?'1 · polyLab':lab==='diffusion'?'1 · diffusionLab':lab==='slablab'?'1 · slabLab':'1 · crystalLab'],[(page==='energy'||page==='jobs'&&savedOverview?.energyComparison)?'energy':'simulation',(page==='energy'||page==='jobs'&&savedOverview?.energyComparison)?'2 · Energy Comparison':'2 · Simulation Designer'],['jobs','3 · Job Builder']]){let a=add(links,'a',label+(p==='jobs'&&read('stale')?' · Review':''));a.href=href(p);if(p===page)a.setAttribute('aria-current','page');}
 if(['simulation','jobs'].includes(page)){nav.append(overview);overview.open=overviewOpen;refreshOverview();}
 nav.append(status);status.textContent=guided&&!quickStart?'Quick Start project unavailable':read('stale')?'Recompile required':guided?'Guided project':'Local project';}
 function progress(values){if(!quickStart)return;const k='simsforge:quickstart-progress:'+requested;let previous={};try{previous=JSON.parse(localStorage.getItem(k))||{}}catch{}localStorage.setItem(k,JSON.stringify({...previous,...values}));}
 function dirty(){context?.invalidate();write('stale',true);progress({compiled:false,packaged:false,analyzed:false,exportId:null});draw()}
 function pending(){write('pendingGeometry',true);dirty();progress({geometry:false})}
 function setup(fn){save=fn;document.addEventListener('input',persist);document.addEventListener('change',persist);document.addEventListener('click',e=>{if(e.target.closest('button'))queueMicrotask(persist)});window.addEventListener('pagehide',()=>{try{save()}catch(e){}})}
 function persist(){if(busy)return;try{refreshOverview();let r=save();if(r?.catch)r.catch(e=>status.textContent='Save failed: '+e.message)}catch(e){status.textContent='Save failed: '+e.message}}
 document.addEventListener('click',async e=>{let a=e.target.closest('.sf-nav a');if(!a)return;e.preventDefault();if(busy)return;busy=true;try{await save();location.href=a.href}catch(err){status.textContent='Save failed: '+err.message;busy=false}});
 if(['builder','standard','slablab'].includes(page)&&(!guided||page==='standard'))write('lab',page);document.body.prepend(nav);let css=document.createElement('style');css.textContent=".sf-nav{box-sizing:border-box;position:fixed;left:max(16px,calc((100vw - 1390px)/2));top:90px;width:264px;max-height:calc(100dvh - 106px);overflow:auto;overscroll-behavior:contain;padding:18px;background:#fff;border:1px solid #dbe2e9;border-radius:12px;z-index:100;display:grid;gap:14px;color:#263b50;font:14px/1.45 system-ui;box-shadow:0 3px 12px #20384e08}.sf-nav-title{font-size:16px;letter-spacing:-.2px}.sf-nav-links{display:grid;gap:4px}.sf-nav a{display:block;padding:9px 10px;color:#526477;text-decoration:none;border-radius:7px}.sf-nav a:hover{background:#f0f4f7}.sf-nav a[aria-current]{background:#e3edf5;color:#245b78;font-weight:700}.sf-nav a:focus-visible,.sf-nav summary:focus-visible{outline:2px solid #487ba8;outline-offset:2px}.sf-nav small{color:#526477}.sf-nav-status{border-top:1px solid #e1e7eb;padding-top:10px}.sf-nav-overview{border-top:1px solid #e1e7eb;padding-top:12px;min-width:0}.sf-nav-overview>summary{cursor:pointer;color:#293e51;font-size:14px;font-weight:700}.sf-nav-overview-body{display:grid;gap:14px;padding-top:14px;min-width:0}.sf-nav-block{display:grid;gap:3px;min-width:0}.sf-nav-block h3{font:600 11px/1.4 system-ui;letter-spacing:.05em;text-transform:uppercase;color:#627586;margin:0 0 2px}.sf-nav-block strong{font-size:13px;line-height:1.45;overflow-wrap:anywhere}.sf-nav-block span{display:block;font-size:12px;color:#526477;overflow-wrap:anywhere}.sf-nav-block .sf-nav-chemistry{font-size:20px;letter-spacing:-.4px;color:#253447}.sf-nav-sequence{margin:0;padding-left:23px;display:grid;gap:10px}.sf-nav-sequence li{padding-left:1px;min-width:0}.sf-nav-sequence li::marker{font-size:12px;font-weight:700;color:#487ba8}.sf-nav-sequence strong{display:block}.sf-nav-sequence span{line-height:1.4;margin-top:2px}@media(min-width:1200px){body{padding-left:294px!important}.sf-nav-design{left:max(16px,calc((100vw - 1274px)/2))}}@media(max-width:1199px){.sf-nav{position:relative;top:auto;left:auto;width:auto;max-height:none;margin:12px 16px;display:grid;gap:10px;padding:12px 16px}.sf-nav-links{display:flex;flex-wrap:wrap;gap:5px}.sf-nav a{padding:7px 9px}.sf-nav-overview-body{grid-template-columns:repeat(auto-fit,minmax(170px,1fr))}.sf-nav-status{padding-top:7px}}";document.head.append(css);draw();
 if(page==='jobs'&&window.DLStore)DLStore.get().then(p=>{savedOverview=p?.compiled&&p?.design?{...p,design:p.design}:p?.draftDesign&&!p.geometryChanged?{...p,design:p.draftDesign}:p?{metadata:p.metadata,data:p.data}:null;draw();}).catch(()=>{});
 return {read,write,fields,apply,setup,dirty,pending,draw,setOverviewProvider,refreshOverview,page,guided,neb,quickStart,href,progress,clean(){write('stale',false);draw()},stale:()=>!!read('stale'),async transfer(p){context?.assert();await globalThis.SFProjectChemistry?.checkData(p.data,p.metadata);context?.setNEB(null);if(guided&&!quickStart)throw Error('Return to Quick Start and open an available guided project.');let old=await DLStore.get();await DLStore.put({...old,...p,...(context?.workspace?{workspaceTypeDerivation:null,workspaceStructure:null}:{}),id:old?.id||p.id,compiled:null,geometryChanged:true,configuration_origin:page==='builder'?'disloLab configuration':page==='slablab'?'slabLab configuration':'crystalLab configuration'});write('pendingGeometry',false);dirty();progress({geometry:true})}};
})();
