/* Project context is distinct from atomic populations and simulation move permissions. */
(function(root){
'use strict';
const M=root.SFWorkspaceModel??(typeof module==='object'&&module.exports?require('./model.js'):null);
const context=()=>{if(!root.SFStage?.valid)return null;const c=root.SFStage.get();return root.SFStage.workspace||c?.plan.scientificContext?c:null;};
function initialHost(elements,registry,current='FCC'){
 if(!Array.isArray(elements)||!elements.length)return null;
 // Prefer a listed prototype, respecting questionnaire element order. No new alloy or ordering is inferred.
 for(const element of elements){const choices=registry.availableLattices(element);if(choices.length)return {element,parent:choices.includes(current)?current:choices[0]};}
 return null;
}
function presetRecipe(preset,domain){
 if(!preset?.composition)throw Error('Choose a chemistry preset.');
 const entries=Object.entries(preset.composition);
 if(!entries.length||entries.some(([e,x])=>!domain.includes(e)||!Number.isFinite(x)||x<=0)||Math.abs(entries.reduce((a,[,x])=>a+x,0)-100)>1e-6)throw Error('Use a project preset with positive substitutional fractions totaling 100 at%.');
 const host=entries.slice().sort((a,b)=>b[1]-a[1])[0][0];
 return {host,composition:Object.fromEntries([[host,preset.composition[host]],...entries.filter(([e])=>e!==host)])};
}
function present(plan,parsed){M.domainCheck(plan,parsed.declaredElements);return parsed;}
async function checkData(data,metadata){const c=context();if(!c||!root.SFStage.workspace)return null;if(!(data instanceof Blob))throw Error('Missing atomic configuration.');return present(c.plan,M.inspectData(await data.text(),metadata));}
function mass(element){const item=root.PolyLabElements?.option('FCC',element,true);if(!item?.mass)throw Error('No atomic mass available for '+element+'.');return item.mass;}
/* Append zero-population types to an independent atomic input copy. Atom positions,
   counts, type IDs, and site catalog are unmodified. Reject unsupported sections. */
function declareTypes(text,metadata,elements,domain,massFor=mass){
 const parsed=M.inspectData(text,metadata);M.domainCheck({elements:domain},parsed.declaredElements);
 if(!elements.length||new Set(elements).size!==elements.length||elements.some(e=>!domain.includes(e)||parsed.declaredElements.includes(e)))throw Error('Choose only undeclared project elements.');
 const parts=text.split(/\r?\n/);let header=-1,masses=-1,atoms=-1;
 for(let i=1;i<parts.length;i++){
  const line=parts[i].split('#',1)[0].trim();if(!line)continue;
  if(/^\d+ atom types$/.test(line)){if(header>=0)throw Error('Duplicate atom-type header.');header=i;}
  if(/^[A-Za-z]/.test(line)){if(line==='Masses'){if(masses>=0)throw Error('Duplicate Masses section.');masses=i;}else if(line==='Atoms'){if(atoms>=0)throw Error('Duplicate Atoms section.');atoms=i;}else throw Error('Declaration supports simple atomic data without additional sections or embedded coefficients.');}
 }
 if(header<0||masses<0||atoms<=masses||header>=masses)throw Error('Unsupported atomic file layout.');
 const typeIndex=parsed.types.length;
 const additions=elements.map((e,i)=>{const m=massFor(e);if(!Number.isFinite(m)||m<=0)throw Error('Invalid atomic mass.');return {type:typeIndex+i+1,element:e,mass:m};});
 // Do not change any existing atomic-coordinate line, including image flags.
 parts[header]=String(typeIndex+additions.length)+' atom types';
 const ending=text.includes('\r\n')?'\r\n':'\n';
 parts.splice(atoms,0,...additions.map(a=>a.type+' '+a.mass+' # '+a.element),'');
 const result=parts.join(ending),md=metadata?structuredClone(metadata):null;
 if(md){if(md.atom_types)for(const a of additions)md.atom_types[a.type]=a.element;if(md.composition)for(const a of additions)md.composition[a.element]=0;}
 const after=M.inspectData(result,md);
 if(after.atomCount!==parsed.atomCount||JSON.stringify(after.composition)!==JSON.stringify(parsed.composition)||after.types.slice(0,typeIndex).some((x,i)=>JSON.stringify(x)!==JSON.stringify(parsed.types[i])))throw Error('Atom population changed during declaration.');
 return {text:result,metadata:md,additions,parsed:after};
}
function element(tag,text){const n=document.createElement(tag);if(text!==undefined)n.textContent=text;return n;}
function mountLab({apply,host,lab}){
 const c=context();if(!c)return;
 const box=element('section');box.className='sf-project-chemistry';box.style.cssText='border:1px solid #c8d9e2;border-radius:8px;padding:13px;margin:12px 0;background:#f7fafb;color:#253447';
 box.id='workspace-lab-chemistry';box.append(element('strong','Project chemistry'),element('p',c.plan.elements.length?c.plan.elements.join(' · ')+' — available species, not initial populations.':'No chemical domain defined. Chemistry can be set later in Project settings.'));
 const jump=element('a','Project settings');jump.href=root.SFStage.back()+'&settings=1';box.append(jump);
 if(c.plan.presets.length){const label=element('label','Host composition preset (optional)'),sel=element('select');sel.setAttribute('aria-label','Host composition preset');sel.add(new Option('Choose preset',''));for(const p of c.plan.presets)sel.add(new Option(p.title,p.id));sel.value=c.task.presetId||'';label.append(sel);const b=element('button','Apply to substitutional sites');b.type='button';b.className='secondary';const status=element('small','No preset is applied automatically. Interstitial occupancy and lattice ordering are separate decisions.');status.setAttribute('role','status');status.style.display='block';b.onclick=()=>{try{const latest=context(),preset=latest?.plan.presets.find(x=>x.id===sel.value);const recipe=presetRecipe(preset,latest?.plan.elements||[]);apply(recipe);status.textContent='Applied '+preset.title+' to host sites. Review the chosen crystal and realized composition.';}catch(e){status.textContent=e.message;}};box.append(label,b,status);}
 (host||document.querySelector('main')).prepend(box);
}
function searchElements(plan,actual){return [...new Set([...actual,...plan.elements])];}
async function verifyDerivation(base,record,file,derivation,domain){
 if(!derivation||derivation.schema!=='simsforge.workspace-type-declaration.v1'||derivation.baseSha256!==record.sha256||!Array.isArray(derivation.steps)||!derivation.steps.length||derivation.steps.length>118||await M.hash(file)!==derivation.derivedSha256)return false;
 try{
  let text=await base.data.text(),md=base.metadata;
  for(const step of derivation.steps){const declared=declareTypes(text,md,step.elements,domain,e=>step.additions.find(a=>a.element===e)?.mass);if(JSON.stringify(declared.additions)!==JSON.stringify(step.additions))return false;text=declared.text;md=declared.metadata;}
  return await M.hash(new Blob([text]))===derivation.derivedSha256;
 }catch{return false;}
}
const api={context,initialHost,presetRecipe,present,checkData,declareTypes,mountLab,searchElements,verifyDerivation};root.SFProjectChemistry=api;if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
