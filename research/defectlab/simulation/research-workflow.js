/* Execution settings only; scientific analyses are selected after execution. */
(()=>{'use strict';let current=null;const host=document.getElementById('researchWorkflow'),lib=window.SFResearchStudy;
const title=document.createElement('h3');title.textContent='Execution settings';const grid=document.createElement('div');grid.className='grid';
function field(label,min,max,value){const l=document.createElement('label');l.textContent=label;const e=document.createElement('input');e.type='number';e.min=min;e.max=max;e.step=1;e.value=value;l.append(e);grid.append(l);return e;}
const replicas=field('Independent replicas',1,20,1),seed=field('Base random seed',1,2147483646,47291);const note=document.createElement('p');note.setAttribute('role','status');host.replaceChildren(title,grid,note);
function settings(){return {intent:'diagnostics',replicas:replicas.valueAsNumber,seed:seed.valueAsNumber};}
function refresh(){const x=window.SFDesignerState?.snapshot?.()??{},d=x.draftDesign??{};host.hidden=!!(window.SF?.guided||window.SF?.neb||x.nebPaths);const eligible=lib.eligible(d);seed.disabled=!eligible;replicas.max=eligible?20:1;const errors=lib.validate({studySettings:settings(),design:d,metadata:x.metadata});note.textContent=errors.join(' ')||(eligible?'Each run starts from the same configuration with independent random seeds.':'This protocol currently supports one run.');note.className=errors.length?'warn':'muted';}
replicas.oninput=seed.oninput=()=>{refresh();if(typeof updateProtocol==='function')updateProtocol()};
window.SFResearchUI={settings:()=>host.hidden?null:settings(),restore:s=>{replicas.value=s?.replicas??1;seed.value=s?.seed??47291;refresh()},refresh};refresh();})();
