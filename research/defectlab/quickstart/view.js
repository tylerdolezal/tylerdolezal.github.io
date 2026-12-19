/* Browser view for the shared Quick Start registries and scoped project handoff. */
(() => {
'use strict';
const Q=globalThis.QuickStart;
const $=id=>document.getElementById(id);
const select=$('selector'), form=$('conditions'), picker=$('picker'), workspace=$('workspace'), status=$('status');
const base=new URL(window.location.href);
const storeKey=id=>'simsforge:quickstart:'+id;
const idPattern=/^[a-zA-Z0-9_-]{1,120}$/;
let pathway='science', active=null;
const describe=(message='')=>{status.textContent=message;status.hidden=!message;};
if(!Q){describe('The workflow catalog could not load. Reload this page before creating a project.');picker.hidden=true;return;}
const create=(type,value,css)=>{const el=document.createElement(type);if(value!=null)el.textContent=value;if(css)el.className=css;return el;};
const link=(text,href)=>{const a=create('a',text,'secondary');a.href=href;return a;};
const scoped=(path,id)=>path+'?'+new URLSearchParams({qs:id}).toString();
const toolsByTask={
  structure:['Open CrystalLab','../standard/index.html'],
  potential:['Open Simulation Designer','../simulation/index.html'],
  conditions:['Review protocol in Simulation Designer','../simulation/index.html'],
  export:['Open Job Builder','../jobs/index.html'],
  analyze:['Open Analyze Results','../analyze/index.html']
};
function summary(w){
  const r=Q.registries;
  const list=create('ul',null,'summary');
  for(const x of [r.systems[w.systemId].title,r.methods[w.methodId].title,
    ...w.observableIds.map(id=>r.observables[id].title)])list.append(create('li',x));
  return list;
}
function renderTaskList(w,project,complete=[]){
  const list=create('ol',null,'tasks');
  const taskStatus=Q.taskStatus(w.id,complete);
  const labels={complete:'Complete',ready:'Ready',blocked:'Waiting on earlier steps',unavailable:'Not built yet'};
  taskStatus.forEach(t=>{
    const row=create('li');
    row.dataset.task=t.id;
    const title=create('h3',t.title);
    row.append(title);
    row.append(create('p',t.description));
    if(project){
      row.append(create('div',labels[t.status],'badge'+(t.status==='blocked'||t.status==='unavailable'?' blocked':'')));
      const target=toolsByTask[t.id];
      if(target&&(t.status!=='blocked'||t.id==='analyze'))row.append(link(target[0],
        t.id==='analyze'?target[1]:scoped(target[1],project.projectId)));
    }
    list.append(row);
  });
  return list;
}
function showDetails(w){
  active=w;
  const node=$('workflow');
  node.replaceChildren();
  const heading=create('h2',w.title);heading.id='workflow-title';
  node.append(heading,create('p',Q.registries.objectives[w.objectiveId].description),summary(w));
  if(!w.available){
    const blockers=create('ul');
    for(const why of w.blockers)blockers.append(create('li',why));
    node.append(create('h3','What needs to be built first'),blockers);
  }
  node.append(create('h3','Research task preview'),renderTaskList(w));
  form.hidden=!w.available;
  $('details').hidden=false;
}
function matching(){
  const query=pathway==='science'?{objectiveId:select.value}:{methodId:select.value};
  const opts=$('options');
  const matches=Q.resolve(query);
  opts.replaceChildren();
  for(const w of matches){
    const btn=create('button',null,'card option');
    btn.type='button';btn.dataset.workflow=w.id;btn.setAttribute('aria-pressed','false');
    btn.append(create('strong',w.title),create('span',w.available?'Available':'Preview only','badge'+(w.available?'':' blocked')));
    btn.onclick=()=>{
      for(const item of opts.querySelectorAll('button'))item.setAttribute('aria-pressed',String(item===btn));
      showDetails(w);
    };
    opts.append(btn);
  }
  if(matches.length===1)opts.firstElementChild.click();
  else {$('details').hidden=true;active=null;}
}
function setPath(next){
  pathway=next;
  const r=Q.registries[next==='science'?'objectives':'methods'];
  $('science').setAttribute('aria-pressed',String(next==='science'));
  $('method').setAttribute('aria-pressed',String(next==='method'));
  $('select-label').textContent=next==='science'?'Scientific objective':'Simulation method';
  select.replaceChildren(...Object.values(r).map(item=>new Option(item.title,item.id)));
  matching();
}
function notice(message){const b=create('p',message,'notice');return b;}
function showProject(project){
  const errors=Q.validateProject(project);
  if(errors.length){describe(errors.join(' '));return;}
  const w=Q.getWorkflow(project.workflowId), c=project.conditions;
  const heading=create('h2',w.title);heading.id='workspace-title';heading.tabIndex=-1;
  picker.hidden=true;
  workspace.hidden=false;
  workspace.replaceChildren(create('p','Your research plan','eyebrow'),heading,
    create('p','This guided workspace is separate from your Custom Build project.'),summary(w),
    create('p',`${c.temperatureK} K · ${c.steps.toLocaleString()} steps · ${c.timestepFs} fs timestep · log every ${c.logEvery.toLocaleString()} steps`));
  const done=[];
  try{
    const progress=JSON.parse(localStorage.getItem('simsforge:quickstart-progress:'+project.projectId));
    if(progress?.geometry===true)done.push('structure');
    if(progress?.compiled===true)done.push('potential','conditions');
    if(progress?.packaged===true)done.push('export');
    if(progress?.analyzed===true)done.push('run','analyze');
  }catch(_){workspace.append(notice('Saved task progress could not be read. Your research plan is still available.'));}
  workspace.append(renderTaskList(w,project,done));
  const actions=create('div',null,'actions');
  const restart=create('a','Start another plan','secondary');
  restart.href=base.pathname;
  actions.append(restart);workspace.append(actions);
  heading.focus();
}
form.onsubmit=event=>{
  event.preventDefault();
  describe();
  try{
    if(!active?.available)throw Error('Select an available workflow.');
    const conditions={};
    for(const key of Object.keys(Q.DEFAULT_CONDITIONS)){
      const value=form.elements.namedItem(key);
      conditions[key]=value.valueAsNumber;
    }
    const project=Q.createProject(active.id,conditions);
    localStorage.setItem(storeKey(project.projectId),JSON.stringify(project));
    location.assign(scoped('index.html',project.projectId));
  }catch(e){describe(e.message||'Could not create the research plan.');}
};
for(const [key,v] of Object.entries(Q.DEFAULT_CONDITIONS))form.elements.namedItem(key).value=v;
$('science').onclick=()=>setPath('science');
$('method').onclick=()=>setPath('method');
select.onchange=matching;
setPath('science');
const existing=base.searchParams.get('qs');
if(existing!==null){
  if(!idPattern.test(existing))describe('This Quick Start project link is invalid.');
  else try{
    const p=JSON.parse(localStorage.getItem(storeKey(existing)));
    if(!p||p.projectId!==existing)throw Error('That project is not saved in this browser. Create a new plan or return to the browser where you started it.');
    showProject(p);
  }catch(e){describe(e.message||'The local research plan could not be read.');}
}
})();
