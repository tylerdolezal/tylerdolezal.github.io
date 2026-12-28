/* Execution settings; optional scalar observables recorded directly during MC. */
(()=>{'use strict';const host=document.getElementById('researchWorkflow'),lib=window.SFResearchStudy;
const title=document.createElement('h3');title.textContent='Execution settings';const grid=document.createElement('div');grid.className='grid';
function field(label,min,max,value){const l=document.createElement('label');l.textContent=label;const e=document.createElement('input');e.type='number';e.min=min;e.max=max;e.step=1;e.value=value;l.append(e);grid.append(l);return e;}
function choice(label,options){const l=document.createElement('label');l.textContent=label;const e=document.createElement('select');for(const [v,n] of options)e.add(new Option(n,v));l.append(e);grid.append(l);return e;}
const replicas=field('Independent replicas',1,20,1),seed=field('Base random seed',1,2147483646,47291);
const record=choice('In-run scalar observables',[['diagnostics','Standard diagnostics'],['csro','Chemical short-range order (CSRO)']]);
const shell=choice('CSRO neighbor shell',[[1,'First shell'],[2,'Second shell'],[3,'Third shell']]);
const burn=field('CSRO initial discard (sweeps)',0,1000000,0),cadence=field('CSRO sample every (attempts)',1,1000000,100);
const note=document.createElement('p');note.setAttribute('role','status');host.replaceChildren(title,grid,note);
let restorePair=null;
function snapshot(){return window.SFDesignerState?.researchContext?.()??{};}
function settings(){const base={intent:record.value,replicas:replicas.valueAsNumber,seed:seed.valueAsNumber};
 if(record.value==='csro'){const types=snapshot().draftDesign?.protocol?.at(-1)?.swap_types??[];const pair=restorePair?.length===2&&restorePair.every(t=>types.includes(t))?restorePair:types.slice(0,2);
 Object.assign(base,{pair,shell:Number(shell.value),burnInSweeps:burn.valueAsNumber,sampleEveryAttempts:cadence.valueAsNumber});}return base;}
function refresh(){const x=snapshot(),d=x.draftDesign??{};host.hidden=!!(window.SF?.guided||window.SF?.neb||x.nebPaths);
 const eligible=lib.eligible(d);seed.disabled=!eligible;replicas.max=eligible?20:1;
 const possible=x.metadata?.geometry==='bulk'&&['FCC','BCC'].includes(x.metadata?.parent)&&d.protocol?.at(-1)?.kind==='canonical_swap'&&d.protocol.slice(0,-1).every(s=>s.kind==='minimization')&&!d.protocol.at(-1).site_permissions;
 record.options[1].disabled=!possible;
 record.parentElement.hidden=!possible&&record.value!=='csro';
 for(const e of [shell,burn,cadence])e.parentElement.hidden=record.value!=='csro';
 const errors=lib.validate({studySettings:settings(),design:d,metadata:x.metadata});
 note.textContent=errors.join(' ')||(record.value==='csro'?'Records the unlike-pair Warren–Cowley parameter directly after selected attempted moves, including rejections. No intermediate structures required.':eligible?'Each run starts from the same configuration with independent random seeds.':'This protocol currently supports one run.');note.className=errors.length?'warn':'muted';
}
for(const e of [replicas,seed,record,shell,burn,cadence])e.oninput=()=>{refresh();if(typeof updateProtocol==='function')updateProtocol();};
window.SFResearchUI={settings:()=>host.hidden?null:settings(),restore:s=>{replicas.value=s?.replicas??1;seed.value=s?.seed??47291;record.value=s?.intent==='csro'?'csro':'diagnostics';restorePair=s?.pair??null;shell.value=s?.shell??1;burn.value=s?.burnInSweeps??0;cadence.value=s?.sampleEveryAttempts??(s?.sampleEverySweeps!=null&&snapshot().draftDesign?.structure?.atom_count?s.sampleEverySweeps*snapshot().draftDesign.structure.atom_count:100);refresh()},refresh};refresh();})();
