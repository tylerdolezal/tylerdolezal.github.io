(() => {
'use strict';
const SCHEMA='simsforge.project-plan.v1', KEY='simsforge:research-projects:v1';
const METHODS=['Canonical MC','SGC-MC','GC-MC','C + SGC-MC','C + GC-MC','SGC + GC-MC','C + SGC + GC-MC','Molecular dynamics','MC / MD','Energy minimization','NEB','Data analysis','Other'];
const STATES=['planned','running','review','rework','accepted'];
const $=id=>document.getElementById(id), now=()=>new Date().toISOString();
const uid=()=>globalThis.crypto?.randomUUID?.()||Date.now().toString(36)+'-'+Math.random().toString(36).slice(2);
const clone=x=>JSON.parse(JSON.stringify(x));
function validate(p){
 if(!p||p.schema!==SCHEMA||typeof p.id!=='string'||!p.id||p.id.length>100||!Array.isArray(p.stages)||p.stages.length>500)throw Error('Invalid project manifest.');
 const str=(v,n=2000)=>typeof v==='string'&&v.length<=n;
 const date=v=>str(v,40)&&!Number.isNaN(Date.parse(v));
 if(!str(p.title,160)||!p.title.trim()||!str(p.objective)||!str(p.chemistry,120)||!str(p.potential,180)||!str(p.temperatures,200)||!str(p.compositions,200)||!date(p.created)||!date(p.updated))throw Error('Invalid project details.');
 SFProjectContext.validate(p.scientificContext);
 const seen=new Map();
 for(const s of p.stages){
  if(!s||!str(s.id,100)||!s.id||seen.has(s.id)||!str(s.title,160)||!s.title.trim()||!METHODS.includes(s.method)||!str(s.configuration,180)||!str(s.conditions,240)||!Number.isInteger(s.replicas)||s.replicas<1||s.replicas>100000||!str(s.criteria)||!str(s.notes)||!STATES.includes(s.status)||!Array.isArray(s.dependencies)||new Set(s.dependencies).size!==s.dependencies.length||s.dependencies.some(d=>!seen.has(d)))throw Error('Invalid stage or dependency order.');
  const validReview=r=>r&&['accepted','rework'].includes(r.decision)&&str(r.evidence,4000)&&r.evidence.trim()&&date(r.date);if(s.review!==null&&!validReview(s.review))throw Error('Invalid scientific review.');if(!Array.isArray(s.reviewHistory)||s.reviewHistory.some(r=>!validReview(r)))throw Error('Invalid review history.');
  if(['accepted','rework'].includes(s.status)&&s.review?.decision!==s.status)throw Error('A reviewed stage requires a recorded decision.');
  if(s.status!=='planned'&&s.dependencies.some(d=>seen.get(d).status!=='accepted'))throw Error('A started stage has an unaccepted prerequisite.');
  seen.set(s.id,s);
 }
 return p;
}
function blocked(p,s){return s.dependencies.filter(id=>p.stages.find(x=>x.id===id)?.status!=='accepted')}
function summary(p,s){try{return JSON.parse(localStorage.getItem(SFStage.draftKey(p.id,s.id)+':package')||'null')}catch{return null}}
function status(p,s){return blocked(p,s).length?'locked':s.status==='planned'?(summary(p,s)?'ready':'draft'):s.status}
function affected(p,id){const ids=new Set([id]);for(const s of p.stages)if(s.dependencies.some(d=>ids.has(d)))ids.add(s.id);return ids}
function resetStages(p,ids){for(const s of p.stages)if(ids.has(s.id)){s.status='planned';s.review=null}}
let projects=[],activeId=null,editingProject=null,editingStage=null,reviewing=null,selectedDeps=new Set(),storageError=null,savedRaw=null,settingsEditor=null;
function read(){try{savedRaw=localStorage.getItem(KEY);const data=JSON.parse(savedRaw||'[]');if(!Array.isArray(data))throw Error('Invalid saved projects.');const ids=new Set();for(const p of data){validate(p);if(ids.has(p.id))throw Error('Duplicate saved project ID.');ids.add(p.id)}projects=data}catch(e){storageError=e.message;projects=[]}}
function tell(msg,error=false){const el=$('message');el.textContent=msg;el.className=error?'error':'';el.hidden=!msg}
function save(next){if(storageError)throw Error('Saved projects could not be read. Changes are disabled to protect your existing data.');if(localStorage.getItem(KEY)!==savedRaw)throw Error('Projects changed in another tab. Reload before saving.');next.forEach(validate);const raw=JSON.stringify(next);localStorage.setItem(KEY,raw);savedRaw=raw;projects=next}
function current(){return projects.find(p=>p.id===activeId)}
function change(fn,msg){try{const next=clone(projects),p=next.find(p=>p.id===activeId);if(!p)throw Error('No project selected.');fn(p);p.updated=now();save(next);render();if(msg)tell(msg);return true}catch(e){tell(e.message,true);return false}}
function node(tag,cls,content){const el=document.createElement(tag);if(cls)el.className=cls;if(content!==undefined)el.textContent=content;return el}
function button(text,cls,fn){const b=node('button',cls,text);b.type='button';b.addEventListener('click',fn);return b}
function link(text,href){const a=node('a','secondary',text);a.href=href;a.target='_blank';a.rel='noopener';return a}
function hideEditors(){for(const id of ['project-editor','stage-editor','review-editor'])$(id).hidden=true;editingProject=null;editingStage=null;reviewing=null;settingsEditor=null}
function openEditor(id){$(id).hidden=false;$(id).scrollIntoView({behavior:'smooth',block:'nearest'})}
function activeCount(p){return p.stages.filter(s=>s.status==='accepted').length}
function openProject(id){activeId=id;hideEditors();history.replaceState(null,'',location.pathname+'?project='+encodeURIComponent(id));render();tell('')}
function goList(){activeId=null;hideEditors();history.replaceState(null,'',location.pathname);render();tell('')}
let showArchived=false;
async function manageProject(id,action){
 const p=projects.find(x=>x.id===id);if(!p)return;
 try{
 if(action==='delete'){
 if(!confirm('Permanently delete “'+p.title+'” and its locally saved designs, packages and review notes? Downloaded files and Knowledge Library records are not affected.'))return;
 if(localStorage.getItem(KEY)!==savedRaw)throw Error('Projects changed in another tab. Reload before deleting.');
 await DLStore.deleteResearchProject(id);
 const prefix=SFStage.draftKey(id,'').replace(/:$/,'')+':';
 for(const k of Object.keys(localStorage))if(k.startsWith(prefix))localStorage.removeItem(k);
 save(projects.filter(x=>x.id!==id));
 }else{const next=clone(projects),q=next.find(x=>x.id===id);q.archived=action==='archive';q.updated=now();save(next);}
 hideEditors();restoreView();render();tell(action==='delete'?'Project deleted.':action==='archive'?'Project archived.':'Project restored.');
 }catch(e){tell(e.message,true)}
}
function renderList(){
 const host=$('project-list');host.replaceChildren();host.className='project-list-grid';
 const visible=projects.filter(p=>!!p.archived===showArchived);
 const toggle=node('div','actions');toggle.style.gridColumn='1 / -1';toggle.append(button('Active projects ('+projects.filter(p=>!p.archived).length+')',showArchived?'secondary':'primary',()=>{showArchived=false;renderList()}),button('Archived ('+projects.filter(p=>p.archived).length+')',showArchived?'primary':'secondary',()=>{showArchived=true;renderList()}));host.append(toggle);
 try{if(JSON.parse(localStorage.getItem('simsforge:workspace:v1')||'[]').length){const a=node('a','secondary','Open previously created workspace preview projects');a.href='../workspace/index.html';toggle.append(a)}}catch{}
 if(!visible.length&&showArchived){host.append(node('p','subtle','No archived projects.'));return}
 if(!visible.length){const box=node('article','card empty');box.append(node('h2','','Create your first research project'),node('p','','Define the study, then add research stages and their prerequisites.'),button('+ Create project','primary',()=>editProject(true)));host.append(box);return}
 for(const p of visible){const box=node('article','card project-tile');box.append(node('h2','',p.title));if(p.objective)box.append(node('p','',p.objective.length>160?p.objective.slice(0,157)+'…':p.objective));
 const bar=progress(p);box.append(bar.label,bar.track);const actions=node('div','actions');if(!p.archived)actions.append(button('Open project →','primary',()=>openProject(p.id)));actions.append(button('Export','secondary',()=>download(p)),button(p.archived?'Restore':'Archive','secondary',()=>manageProject(p.id,p.archived?'restore':'archive')),button('Delete','danger-link',()=>manageProject(p.id,'delete')));box.append(actions);host.append(box)}
}
function progress(p){const n=activeCount(p),total=p.stages.length,label=node('div','progress-line');label.append(node('span','',n+' of '+total+' stages accepted'),node('strong','',total?Math.round(n/total*100)+'%':'0%'));const track=node('div','progress-track'),fill=node('div','progress-fill');fill.style.width=(total?n/total*100:0)+'%';track.setAttribute('role','progressbar');track.setAttribute('aria-label','Accepted stages');track.setAttribute('aria-valuemin','0');track.setAttribute('aria-valuemax',String(total||1));track.setAttribute('aria-valuenow',String(n));track.append(fill);return{label,track}}
function renderOverview(p){const host=$('overview');host.replaceChildren();const top=node('div','overview-head'),left=node('div');left.append(node('p','eyebrow','Project overview'),node('h2','',p.title));if(p.objective)left.append(node('p','',p.objective));const actions=node('div','actions');actions.append(button('Project settings','secondary',()=>editProject(false)),button('Export project','secondary',()=>download(p)));top.append(left,actions);host.append(top);const saved=p.stages.map(s=>summary(p,s)).filter(Boolean),ctx=p.scientificContext;const values=[['Chemical domain',ctx?.elements?.join(' · ')],['Chemistry used',[...new Set(saved.map(s=>s.chemistry).filter(Boolean))].join(' · ')],['Potential families',ctx?.families?.join(' · ')],['Potentials used',[...new Set(saved.map(s=>s.potential).filter(Boolean))].join(' · ')],['Registered models',ctx?.models?.map(m=>m.title).join(' · ')],['Research methods',ctx?.methods?.join(' · ')],['Temperatures (K)',[...new Set(saved.flatMap(s=>s.temperatures||[]))].sort((a,b)=>a-b).join(', ')],['Saved simulations',saved.length?String(saved.length)+' / '+p.stages.length:'']].filter(x=>x[1]);if(values.length){const metrics=node('div','metrics');for(const [label,value] of values){const m=node('div','metric');m.append(node('span','',label),node('strong','',value));metrics.append(m)}host.append(metrics)}const bar=progress(p);host.append(bar.label,bar.track)}
const statusNames={draft:'Not designed',ready:'Ready',locked:'Locked',running:'In progress',review:'Awaiting review',rework:'Needs more work',accepted:'Accepted'};
const statusIcons={draft:'○',ready:'○',locked:'🔒',running:'◔',review:'◷',rework:'!',accepted:'✓'};
// Reordering changes presentation order only; all scientific artifacts use stable stage IDs.
let dragging=null;
function reorderCandidate(p,source,target){
 const list=p?.stages||[],from=list.findIndex(s=>s.id===source),to=list.findIndex(s=>s.id===target);
 if(from<0||to<0)return {error:'Stage not found.'};
 if(from===to)return {order:list,unchanged:true};
 const order=list.slice();order.splice(to,0,order.splice(from,1)[0]);
 const positions=new Map(order.map((s,i)=>[s.id,i]));
 for(const step of order)for(const dep of step.dependencies)if(!positions.has(dep)||positions.get(dep)>=positions.get(step.id)){
  const prerequisite=list.find(s=>s.id===dep);
  return {error:'“'+step.title+'” must remain after its prerequisite “'+(prerequisite?.title||'Unknown stage')+'”.'};
 }
 return {order};
}
function clearDragMarkers(){for(const box of $('stages').children)box.classList.remove('drop-target','drop-invalid','dragging')}
function moveStage(source,target,{focus=false}={}){
 const p=current(),candidate=reorderCandidate(p,source,target);
 if(candidate.error){tell(candidate.error,true);return false}
 if(candidate.unchanged)return false;
 if(editingProject||editingStage||reviewing){tell('Save or cancel the open editor before reordering stages.',true);return false}
 const success=change(plan=>{const result=reorderCandidate(plan,source,target);if(result.error)throw Error(result.error);plan.stages=result.order;},'Stage order updated. Saved designs, packages and dependencies are unchanged.');
 if(success&&focus)for(const box of $('stages').children)if(box.dataset.stageId===source){box.querySelector('.stage-grip')?.focus();break}
 return success;
}
function attachReorder(box,head,p,s,i){
 box.dataset.stageId=s.id;
 const label=node('div','stage-order'),grip=node('button','stage-grip','⠿');
 grip.type='button';grip.draggable=true;grip.title='Drag to reorder; arrow keys also move the stage';
 grip.setAttribute('aria-label','Reorder '+s.title+' (arrow keys move earlier or later)');
 grip.setAttribute('aria-keyshortcuts','ArrowLeft ArrowRight ArrowUp ArrowDown');
 grip.addEventListener('keydown',e=>{
  const delta=['ArrowLeft','ArrowUp'].includes(e.key)?-1:['ArrowRight','ArrowDown'].includes(e.key)?1:0;
  if(!delta)return;e.preventDefault();const target=p.stages[i+delta];if(target)moveStage(s.id,target.id,{focus:true});
 });
 grip.addEventListener('dragstart',e=>{
  if(editingProject||editingStage||reviewing){e.preventDefault();tell('Save or cancel the open editor before reordering stages.',true);return}
  dragging={project:p.id,stage:s.id};e.dataTransfer.effectAllowed='move';e.dataTransfer.setData('text/plain',s.id);
  if(e.dataTransfer.setDragImage)e.dataTransfer.setDragImage(box,Math.min(30,box.offsetWidth),Math.min(24,box.offsetHeight));
  box.classList.add('dragging');
 });
 grip.addEventListener('dragend',()=>{dragging=null;clearDragMarkers()});
 const direction=(delta,text,description)=>{const b=button(text,'stage-nudge',()=>{const target=p.stages[i+delta];if(target)moveStage(s.id,target.id,{focus:true})});b.title=description;b.setAttribute('aria-label',description+' '+s.title);b.disabled=!p.stages[i+delta];return b};
 const nudge=node('span','stage-nudges');nudge.append(direction(-1,'←','Move earlier'),direction(1,'→','Move later'));
 label.append(grip,node('span','stage-index','STAGE '+String(i+1).padStart(2,'0')),nudge);head.append(label);
 box.addEventListener('dragover',e=>{
  if(!dragging||dragging.project!==p.id||dragging.stage===s.id)return;
  e.preventDefault();const result=reorderCandidate(current(),dragging.stage,s.id);
  box.classList.toggle('drop-target',!result.error);box.classList.toggle('drop-invalid',!!result.error);e.dataTransfer.dropEffect='move';
 });
 box.addEventListener('dragleave',e=>{if(!box.contains(e.relatedTarget)){box.classList.remove('drop-target','drop-invalid')}});
 box.addEventListener('drop',e=>{
  if(!dragging||dragging.project!==p.id)return;
  e.preventDefault();const source=dragging.stage;dragging=null;clearDragMarkers();moveStage(source,s.id);
 });
}
function renderStages(p){const host=$('stages');host.replaceChildren();
 if(!p.stages.length){const empty=node('article','card empty');empty.append(node('h3','','No research stages yet'),node('p','','Add your first simulation or analysis task.'),button('+ Add first stage','primary',()=>editStage(null)));host.append(empty);return}
 p.stages.forEach((s,i)=>{const state=status(p,s),box=node('article','card stage '+state),head=node('div','stage-head');attachReorder(box,head,p,s,i);head.append(node('span','status-chip '+state,statusIcons[state]+' '+statusNames[state]));box.append(head,node('h3','',s.title));const info=summary(p,s),meta=node('ul','stage-meta');if(info){meta.append(node('li','stage-type',(info.methods||[]).join(' · ')||'Simulation'));if(info.chemistry||info.configuration)meta.append(node('li','',[info.chemistry,info.configuration].filter(Boolean).join(' · ')));meta.append(node('li','',[info.potential,info.atoms?Number(info.atoms).toLocaleString()+' atoms':null].filter(Boolean).join(' · ')));if(info.composition)meta.append(node('li','','Initial: '+info.composition));if(info.temperatures?.length)meta.append(node('li','',info.temperatures.join(', ')+' K'));meta.append(node('li','',info.replicas+' replica'+(info.replicas===1?'':'s')+' / condition'+(info.conditions?' · '+info.conditions+' conditions':'')));box.append(meta)}else box.append(node('p','','Design this stage using any simsForge laboratory or import a configuration directly.'));
 if(s.reviewHistory.length){const d=node('details','evidence');d.append(node('summary','','Manual review history ('+s.reviewHistory.length+')'));for(const r of [...s.reviewHistory].reverse()){d.append(node('p','',new Date(r.date).toLocaleString()+' · '+(r.decision==='accepted'?'Accepted':'Needs more work')),node('p','',r.evidence))}box.append(d)}
 const dep=node('div','dependency-line'),ids=state==='locked'?blocked(p,s):s.dependencies;
 dep.textContent=ids.length?(state==='locked'?'Waiting for: ':'Prerequisites: ')+ids.map(id=>String(p.stages.findIndex(x=>x.id===id)+1).padStart(2,'0')+' · '+p.stages.find(x=>x.id===id).title).join('; '):'No prerequisites';box.append(dep);
 const actions=node('div','stage-actions');
 if(['draft','ready','locked','rework'].includes(state)) {const design=node('a',info?'secondary':'primary',info?'Edit simulation':'Design simulation →');design.href=SFStage.href('custom/index.html',{p:p.id,s:s.id});actions.append(design)}
 if(info&&['ready','running','rework'].includes(state))actions.append(button('Download simulation ZIP','primary',()=>downloadStage(s.id)));
 if(state==='locked'){const locked=button('Download locked','secondary',()=>{});locked.disabled=true;actions.append(locked)}
 if(state==='running')actions.append(button('Results ready','secondary',()=>transition(s.id,'review')));
 if(state==='review')actions.append(link('Analyze ↗','../analyze/index.html'),button('Review results','primary',()=>openReview(s.id)));
 if(state==='accepted')actions.append(button('Reopen','secondary',()=>reopen(s.id)));
 if(state==='running'||state==='review')actions.append(button('Reopen','secondary',()=>reopen(s.id)));
 if(state!=='accepted'&&state!=='locked')actions.append(button('Mark complete','secondary',()=>openReview(s.id,true)));actions.append(button('Edit','text-link',()=>editStage(s.id)));box.append(actions);host.append(box)
 });
}
function render(){const p=current();$('project-list').hidden=!!p;$('project-view').hidden=!p;$('page-title').textContent=p?'Projects / Workspace':'Projects';$('new-project').textContent=p?'All projects':'+ New project';$('new-project').className=p?'secondary':'primary';if(p){renderOverview(p);renderStages(p)}else renderList()}
function editProject(isNew){hideEditors();editingProject=isNew?'new':activeId;const p=isNew?{}:current(),form=$('project-form');for(const name of ['title','objective'])form.elements[name].value=p[name]||'';$('project-editor-title').textContent=isNew?'New project':'Project settings';
 const observed=(p.stages||[]).map(st=>({...summary(p,st),title:st.title})).filter(x=>x.chemistry||x.potential);settingsEditor=SFProjectSettingsUI.mount($('scientific-context'),SFProjectContext.suggested(p,observed),observed.filter(x=>x.potential),p.id);
 if(isNew&&!current()){$('project-view').hidden=false;$('overview').hidden=true;$('stages').hidden=true;document.querySelector('.section-head').hidden=true}
 else{$('overview').hidden=false;$('stages').hidden=false;document.querySelector('.section-head').hidden=false}
 openEditor('project-editor');form.elements.title.focus()}
function restoreView(){for(const e of [$('overview'),$('stages'),document.querySelector('.section-head')])e.hidden=false}
$('project-form').addEventListener('submit',async e=>{
 e.preventDefault();const editor=settingsEditor,editing=editingProject,form=e.target,submit=form.querySelector('button[type=submit]');if(!editor||submit.disabled)return;
 const data={};for(const k of ['title','objective'])data[k]=form.elements[k].value.trim();if(!data.title){tell('Enter a project name.',true);return}
 const id=editing==='new'?uid():editing;
 submit.disabled=true;try{
  const prepared=await editor.collect();if(settingsEditor!==editor||editingProject!==editing)throw Error('Project editor changed. Save again.');
  if(localStorage.getItem(KEY)!==savedRaw)throw Error('Projects changed in another tab. Reload before saving.');
  if(prepared.payloads.length)await DLStore.saveProjectPotentialFiles(id,prepared.payloads);
  if(settingsEditor!==editor||editingProject!==editing)throw Error('Project editor changed. Save again.');
  data.scientificContext=prepared.context;
  if(editing==='new'){const p={schema:SCHEMA,id,chemistry:'',potential:'',temperatures:'',compositions:'',...data,created:now(),updated:now(),stages:[]};save([...projects,p]);restoreView();openProject(p.id);tell('Project created.')}
  else if(change(p=>Object.assign(p,data),'Project settings saved. Existing designs, packages and approvals are unchanged.'))hideEditors();
 }catch(err){tell(err.message,true)}finally{submit.disabled=false}
});
function editStage(id){hideEditors();const p=current(),s=p.stages.find(x=>x.id===id),form=$('stage-form');editingStage=id||'new';$('stage-editor-title').textContent=s?'Edit research stage':'New research stage';$('delete-stage').hidden=!s;form.elements.title.value=s?.title||'';
 const prior=s?p.stages.slice(0,p.stages.indexOf(s)):p.stages;selectedDeps=new Set(s?.dependencies||[]);const host=$('dependencies');host.replaceChildren();if(!prior.length)host.append(node('span','subtle','No earlier stages.'));for(const [i,d] of prior.entries()){const b=button(String(i+1).padStart(2,'0')+' · '+d.title,'',()=>{if(selectedDeps.has(d.id))selectedDeps.delete(d.id);else selectedDeps.add(d.id);b.setAttribute('aria-pressed',String(selectedDeps.has(d.id)))});b.setAttribute('aria-pressed',String(selectedDeps.has(d.id)));host.append(b)}openEditor('stage-editor');form.elements.title.focus()}
$('stage-form').addEventListener('submit',e=>{e.preventDefault();const p=current(),form=e.target,old=p.stages.find(x=>x.id===editingStage),data={};data.title=form.elements.title.value.trim();data.dependencies=p.stages.filter(s=>selectedDeps.has(s.id)).map(s=>s.id);if(!data.title){tell('Enter a stage name.',true);return}
 const changed=old&&Object.keys(data).some(k=>!['title','notes'].includes(k)&&JSON.stringify(old[k])!==JSON.stringify(data[k]));const ids=old?affected(p,old.id):new Set();if(changed&&p.stages.some(s=>ids.has(s.id)&&s.status!=='planned')&&!confirm('Changing this stage will reset its progress and all dependent stage approvals (review history is retained). Continue?'))return;
 if(change(p=>{if(old){Object.assign(p.stages.find(s=>s.id===old.id),data);if(changed)resetStages(p,ids)}else p.stages.push({id:uid(),method:'Other',configuration:'',conditions:'',replicas:1,criteria:'',notes:'',...data,status:'planned',review:null,reviewHistory:[]})},old?'Stage updated.':'Stage added.')){if(changed||old&&old.title!==data.title){localStorage.removeItem(SFStage.draftKey(p.id,old.id)+':package');render()}hideEditors()}
});
$('delete-stage').addEventListener('click',()=>{const p=current(),s=p.stages.find(x=>x.id===editingStage);if(!s)return;if(p.stages.some(x=>x.dependencies.includes(s.id))){tell('Remove this stage from its dependent stages before deleting it.',true);return}if(confirm('Remove this stage and its review notes?')&&change(p=>{p.stages=p.stages.filter(x=>x.id!==s.id)},'Stage removed.'))hideEditors()});
async function downloadStage(id){const p=current(),s=p?.stages.find(x=>x.id===id),info=s&&summary(p,s);try{if(!info||!SFStage.ready(p.id,id)||!['planned','rework','running'].includes(s.status))throw Error('Stage is not ready for download.');const saved=await DLStore.getStagePackage(p.id,id);if(!saved||!(saved.blob instanceof Blob)||saved.summary.exportId!==info.exportId||summary(p,s)?.exportId!==info.exportId||!SFStage.ready(p.id,id)||localStorage.getItem(KEY)!==savedRaw)throw Error('Saved package is missing or changed. Reload or save the simulation again.');if(s.status!=='running'&&!change(plan=>{const x=plan.stages.find(x=>x.id===id);x.status='running';x.review=null},'Package ready for download. Submit it on your compute system when ready.'))return;const url=URL.createObjectURL(saved.blob),a=node('a');a.href=url;a.download=saved.summary.filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000)}catch(e){tell(e.message,true)}}
function transition(id,to){const p=current(),s=p.stages.find(x=>x.id===id);if(!s||blocked(p,s).length){tell('Complete prerequisites first.',true);return}if((to==='running'&&!['planned','rework'].includes(s.status))||(to==='review'&&s.status!=='running'))return;hideEditors();change(p=>{const x=p.stages.find(s=>s.id===id);x.status=to;x.review=null},to==='running'?'Stage started. Use the standalone builder or analyzer to work on it.':'Stage ready for manual scientific review.')}
let manualReview=false;
function openReview(id,manual=false){const p=current(),s=p.stages.find(x=>x.id===id);if(!s||(!manual&&s.status!=='review')||blocked(p,s).length)return;hideEditors();manualReview=manual;reviewing=id;$('review-title').textContent='Review · '+s.title;$('review-criteria').textContent=s.criteria?'Acceptance criteria: '+s.criteria:'No explicit acceptance criteria recorded.';$('review-form').elements.evidence.value=manual?'Previously completed work; manually accepted by researcher.':'';openEditor('review-editor');$('review-form').elements.evidence.focus()}
function review(decision){const p=current(),s=p.stages.find(x=>x.id===reviewing),evidence=$('review-form').elements.evidence.value.trim();if(!s||(!manualReview&&s.status!=='review')||blocked(p,s).length)return;if(!evidence){tell('Record the scientific evidence for your decision.',true);$('review-form').elements.evidence.focus();return}if(change(p=>{const x=p.stages.find(s=>s.id===reviewing);x.review={decision,evidence,date:now()};x.reviewHistory.push(x.review);x.status=decision},decision==='accepted'?'Manual review accepted. Dependent stages are now checked for readiness.':'Review recorded. Stage needs more work.'))hideEditors()}
function reopen(id){const p=current(),ids=affected(p,id),n=p.stages.filter(s=>ids.has(s.id)&&s.id!==id&&s.status!=='planned').length;if(!confirm('Reopen this stage? '+(n?'This will also reset '+n+' downstream stage(s), retaining their review history.':'Dependent stages will be locked until it is accepted again.')))return;hideEditors();change(p=>resetStages(p,ids),'Stage reopened; dependent stages locked.')}
function download(p){const blob=new Blob([JSON.stringify(p,null,2)+'\n'],{type:'application/json'}),url=URL.createObjectURL(blob),a=node('a');a.href=url;a.download=(p.title.replace(/[^a-z0-9]+/gi,'_').replace(/^_|_$/g,'').slice(0,70)||'simsForge_project')+'.json';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000)}
$('import-file').addEventListener('change',async e=>{const file=e.target.files[0];if(!file)return;try{if(file.size>8*1024*1024)throw Error('Project manifest exceeds 8 MB.');const p=validate(JSON.parse(await file.text()));if(projects.some(x=>x.id===p.id))throw Error('This project ID is already saved. Existing work was not overwritten.');save([...projects,p]);restoreView();openProject(p.id);tell('Project imported.')}catch(err){tell(err.message,true)}finally{e.target.value=''}});
$('import-btn').addEventListener('click',()=>$('import-file').click());$('new-project').addEventListener('click',()=>current()?goList():editProject(true));$('add-stage').addEventListener('click',()=>editStage(null));$('cancel-project').addEventListener('click',()=>{hideEditors();restoreView();render()});$('cancel-stage').addEventListener('click',hideEditors);$('cancel-review').addEventListener('click',hideEditors);$('review-form').addEventListener('submit',e=>{e.preventDefault();review('accepted')});$('needs-work').addEventListener('click',()=>review('rework'));
window.addEventListener('pageshow',e=>{if(e.persisted){read();render()}});window.addEventListener('storage',e=>{if(e.key?.startsWith('SimsForge:')&&e.key.endsWith(':package'))render()});read();const requested=new URLSearchParams(location.search).get('project');if(projects.some(p=>p.id===requested&&!p.archived))activeId=requested;render();if(current()&&new URLSearchParams(location.search).get('settings')==='1')editProject(false);if(storageError)tell('Projects could not be loaded: '+storageError,true);else if(requested&&!current())tell('Project not found in this browser. Import its saved manifest to continue.',true);
})();