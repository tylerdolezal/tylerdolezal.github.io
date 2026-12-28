/* Settings editor used by the original project manager. File sets are staged until Save project. */
(function(root){
'use strict';
const C=root.SFProjectContext;
function mount(host,initial,observed,projectId){
 host.replaceChildren();const context=structuredClone(initial);
 const e=(tag,text,parent=host)=>{const x=document.createElement(tag);if(text!==undefined)x.textContent=text;parent.append(x);return x;};
 const button=(label,parent,fn)=>{const b=e('button',label,parent);b.type='button';b.className='secondary';b.onclick=fn;return b;};
 const group=(label,hint)=>{const f=e('fieldset',undefined);e('legend',label,f);if(hint)e('p',hint,f).className='subtle';return f;};
 const chemistry=group('Chemical domain','Select elements that may participate across the project. This does not set the initial composition or insert atoms.');
 const grid=e('div',undefined,chemistry),chosen=e('p','',chemistry);chosen.className='subtle';
 const table=SFPeriodicTable.mount(grid,{label:'Project chemical domain',symbols:C.ELEMENTS,onPick:s=>{const i=context.elements.indexOf(s);if(i<0)context.elements.push(s);else context.elements.splice(i,1);refresh();}});
 function refresh(){table.refresh(s=>({selected:context.elements.includes(s)}));chosen.textContent=context.elements.length?'Selected: '+context.elements.join(' · '):'Not specified';}
 refresh();
 function toggles(label,hint,options,key){const f=group(label,hint),row=e('div',undefined,f);row.className='dependency-options';for(const item of options){const b=button(item,row,()=>{const i=context[key].indexOf(item);if(i<0)context[key].push(item);else context[key].splice(i,1);b.setAttribute('aria-pressed',String(context[key].includes(item)));});b.setAttribute('aria-pressed',String(context[key].includes(item)));}return f;}
 toggles('Potential families','Optional. Select as many families as you want to investigate.',C.FAMILIES,'families');
 const models=group('Specific potentials or models','Optional. Save a named parameterization, upload its files, or reuse potentials already used by your research stages.');
 const saved=e('div',undefined,models);saved.className='project-model-list';
 const drafts=e('div',undefined,models);
 let rows=[];
 function draw(){saved.replaceChildren();for(const m of context.models){const card=e('div',undefined,saved);card.className='project-model';e('strong',m.title,card);e('p',m.family+(m.pairStyle?' · '+m.pairStyle:'')+(m.files.length?' · '+m.files.map(f=>f.name).join(', '):' · model reference only'),card);if(projectId&&m.files.length){const row=e('div',undefined,card);row.className='dependency-options';const status=e('p','',card);for(const desc of m.files)button('Download '+desc.name,row,async()=>{try{const files=await C.verifyFiles(m,await DLStore.readProjectPotentialFiles(projectId,m.id)),file=files.find(f=>f.name===desc.name);const u=URL.createObjectURL(file),a=e('a',undefined,card);a.href=u;a.download=file.name;a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(u),1000);status.textContent=''}catch(err){status.textContent=err.message}});}
 button('Remove reference',card,()=>{context.models=context.models.filter(x=>x.id!==m.id);draw();});}}
 draw();
 button('+ Add potential or model',models,()=>{
  const card=e('div',undefined,drafts);card.className='project-model';
  const label=(text,tag)=>{const l=e('label',text,card);return e(tag,undefined,l);};
  const name=label('Model / parameterization name (optional if files selected)','input');name.maxLength=160;name.placeholder='e.g. Fe-O ACE or MACE-MP-0';
  const family=label('Model family','select');for(const f of C.FAMILIES)family.add(new Option(f,f));family.value=context.families[0]||'ACE / PACE';
  const style=label('LAMMPS pair style (optional)','select');const update=()=>{style.replaceChildren(new Option('Choose later',''));for(const v of C.STYLES[family.value]||[])style.add(new Option(v,v));if((C.STYLES[family.value]||[]).length===1)style.value=C.STYLES[family.value][0];style.disabled=!(C.STYLES[family.value]||[]).length;};family.onchange=update;update();
  const files=label('Potential files (optional)','input');files.type='file';files.multiple=true;
  const r={name,family,style,files,card};rows.push(r);button('Remove',card,()=>{rows=rows.filter(x=>x!==r);card.remove()});
 });
 if(observed.length){const details=e('details',undefined,models);details.open=true;e('summary','Potentials already used in saved stages',details);for(const obs of observed)e('p',obs.potential+' · '+obs.title,details).className='subtle';e('p','These stay with their original simulations and are available for reuse in Simulation Designer when the original files are still saved.',details).className='subtle';}
 toggles('Likely research methods','Optional preferences. Every simulation method remains available.',C.METHODS,'methods');
 return {async collect(){
  const result=structuredClone(context),payloads=[];
  for(const r of rows){const files=[...r.files.files];if(!r.name.value.trim()&&!files.length)continue;const model=await C.buildModel({title:r.name.value,family:r.family.value,pairStyle:r.style.value,files});result.models.push(model);if(!result.families.includes(model.family))result.families.push(model.family);if(files.length)payloads.push({id:model.id,files});}
  C.validate(result);return {context:result,payloads};
 }};
}
root.SFProjectSettingsUI={mount};
})(globalThis);
