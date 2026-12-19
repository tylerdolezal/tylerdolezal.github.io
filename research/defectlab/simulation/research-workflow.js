/* Optional study intent. This changes the native job manifest, not its protocol order. */
(() => {
'use strict';
const ui=()=>document.getElementById('researchWorkflow');
const lib=window.SFResearchStudy;
let current=null,view=null;
const getState=()=>window.SFDesignerState?.snapshot?.()??{};
const element=(tag,text)=>{const e=document.createElement(tag);if(text!==undefined)e.textContent=text;return e};
const field=(title,control)=>{const label=element('label',title);label.append(control);return label};
function makeNumber(name,min,max){const e=element('input');e.type='number';e.min=min;e.max=max;e.step=1;e.id='study-'+name;
 e.oninput=()=>{
  const value=e.value===''?null:e.valueAsNumber;
  if(!current){if(name!=='replicas'||value===null)return;current={...lib.defaults(),replicas:value};sync();}
  else current[name]=value;
  refresh();
 };return e}
function makeSelect(name,items,onChange){const e=element('select');e.id='study-'+name;e.replaceChildren(...items.map(([val,title])=>new Option(title,val)));e.onchange=()=>onChange(e.value);return e}
function make(){
 const host=ui();if(!host||!lib||view)return;
 const wrap=element('details');wrap.className='config-details';const summary=element('summary','Study intent and independent replicas');
 const intro=element('p','Optional. Save the scientific question and sampling plan with the job so Analyze Results can pick the analysis without asking again.');
 const checkbox=element('input');checkbox.type='checkbox';checkbox.id='study-enabled';
 checkbox.onchange=()=>{current=checkbox.checked?lib.defaults():null;sync();refresh()};
 const panel=element('div');const grid=element('div');grid.className='grid';
 const intent=makeSelect('intent',[['diagnostics','Run diagnostics'],['csro','Chemical short-range order (CSRO)']],v=>{current.intent=v;sync();refresh()});
 const replicas=makeNumber('replicas',1,20),seed=makeNumber('seed',1,2147483646);
 const controls=element('div');controls.className='panelnote';
 const caption=element('p','Independent replicas repeat the whole protocol from the same starting structure with different random seeds. This option currently supports Python MC, with optional minimization.');
 caption.className='muted';
 controls.append(field('Independent replicas',replicas),caption);
 grid.append(field('Scientific intent',intent),field('Base random seed',seed));
 const options=element('div');options.className='grid';
 const center=makeSelect('center',[],v=>{current.pair[0]=Number(v);refresh()});
 const neighbor=makeSelect('neighbor',[],v=>{current.pair[1]=Number(v);refresh()});
 const shell=makeSelect('shell',[[1,'1st'],[2,'2nd'],[3,'3rd']],v=>{current.shell=Number(v);refresh()});
 const burnInSweeps=makeNumber('burnInSweeps',0,1000000),sampleEverySweeps=makeNumber('sampleEverySweeps',1,1000000);
 options.append(field('Central species',center),field('Neighbor species',neighbor),field('Neighbor shell',shell),field('Burn-in (MC sweeps)',burnInSweeps),field('Sample every (MC sweeps)',sampleEverySweeps));
 const note=element('p');note.setAttribute('role','status');const scope=element('p','Replicas start from the same input configuration with different seeds. CSRO is recorded from live atomic identities during canonical sampling; no trajectory import is needed.');
 controls.append(note);panel.append(grid,options,scope);wrap.append(summary,intro,field('Include a study plan',checkbox),panel);host.replaceChildren(controls,wrap);
 view={wrap,host,checkbox,panel,options,note,intent,replicas,seed,center,neighbor,shell,burnInSweeps,sampleEverySweeps};
}
function resolve(){
 const x=getState(),d=x.draftDesign??{};
 const design={...d,structure:{...d.structure,atom_count:d.structure?.atom_count??x.structure?.n}};
 return {x,design};
}
function sync(){
 if(!view)return;view.checkbox.checked=!!current;view.panel.hidden=!current;view.replicas.value=current?.replicas??1;if(!current)return;
 for(const k of ['intent','replicas','seed','shell','burnInSweeps','sampleEverySweeps'])view[k].value=current[k]??'';
}
function refresh(){
 make();if(!view)return;
 const {x,design}=resolve();
 view.host.hidden=!!(window.SF?.guided||window.SF?.neb||x.nebPaths||design.protocol?.some(s=>s.kind==='neb'));
 if(!current||view.host.hidden){view.note.textContent='';return;}
 view.options.hidden=current.intent!=='csro';
 if(current.intent==='csro'){
  const map=lib.mapping(design);const last=design.protocol?.at(-1);
  const choices=(last?.kind==='canonical_swap'?last.swap_types??[]:Object.keys(map).map(Number)).filter(t=>map[t]);
  if(current.pair.length===0&&choices.length>=2)current.pair=choices.slice(0,2);
  for(const [i,el] of [view.center,view.neighbor].entries()){
   const vals=new Set(choices);
   const items=[new Option('Choose species',''),...choices.map(t=>new Option(map[t]+' · type '+t,t))];
   if(current.pair[i]&&!vals.has(current.pair[i]))items.push(new Option('Unavailable type '+current.pair[i],current.pair[i]));
   el.replaceChildren(...items);el.value=current.pair[i]||'';
  }
 }
 const errors=!x.hasConfiguration?['Import a configuration to check study compatibility.']:lib.validate({studySettings:current,design,metadata:x.metadata});
 view.note.textContent=errors.length?errors.join(' '):(current.replicas+' independent '+(current.replicas===1?'replica':'replicas')+' · '+(current.intent==='csro'?'Warren–Cowley CSRO from post-burn-in samples':'record the run for analysis'));
 view.note.className=errors.length?'warn':'ok';
 view.replicas.setAttribute('aria-invalid',String(errors.some(e=>/replica|base seed/i.test(e))));
}
window.SFResearchUI={
 settings:()=>current&&!view?.host.hidden?structuredClone(current):null,
 restore:s=>{make();current=s?{...lib.defaults(),...s,pair:Array.isArray(s.pair)?s.pair.slice():[]}:null;if(current&&view)view.wrap.open=true;sync();refresh()},
 refresh
};
make();sync();refresh();
})();
