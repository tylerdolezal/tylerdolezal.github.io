'use strict';
(()=>{
const $=id=>document.getElementById(id),E=SFEnergy, cases=[];let current=null,file=null,relax='fixed',busy=false;
const node=(tag,txt,parent)=>{const x=document.createElement(tag);if(txt!=null)x.textContent=txt;if(parent)parent.append(x);return x};
const button=(p,label,fn)=>{const b=node('button',label,p);b.type='button';b.className='secondary';b.onclick=fn;return b};
const status=(message,error=false)=>{$('status').textContent=message;$('status').className=error?'error':''};
const boundary=()=>['x','y','z'].map(k=>$('b'+k).value);
for(const k of ['x','y','z']){const d=node('div',null,$('boundary')),l=node('label',k.toUpperCase()+' boundary',d),select=node('select',null,d);select.id=l.htmlFor='b'+k;for(const [v,t] of [['p','Periodic'],['f','Fixed'],['s','Shrink-wrap'],['m','Minimum shrink-wrap']]){const o=node('option',t,select);o.value=v}select.onchange=()=>{if(!boundary().every(x=>x==='p'))setRelax('fixed')}}
function setRelax(v){relax=v;for(const b of $('relax').children)b.setAttribute('aria-pressed',String(b.dataset.mode===v))}
$('relax').onclick=e=>{if(!e.target.dataset.mode)return;if(e.target.dataset.mode==='iso'&&!boundary().every(x=>x==='p'))return status('Cell relaxation requires three periodic boundaries.',true);setRelax(e.target.dataset.mode)};
let fieldId=0;function field(p,label,type,value){const d=node('div',null,p);const l=node('label',label,d);const i=node('input',null,d);l.htmlFor=i.id='ec-field-'+(++fieldId);i.type=type;i.value=value;if(type==='number')i.step='any';return i}
function render(){
 const host=$('cases');host.replaceChildren();
 cases.forEach((c,i)=>{
  const card=node('article',null,host);card.className='case';node('h3',i===0?'Reference':'Configuration '+(i+1),card);
  const name=node('input',null,card);name.value=c.label;name.setAttribute('aria-label','Configuration '+(i+1)+' name');name.oninput=()=>c.label=name.value;
  node('p',c.structure.atoms.length.toLocaleString()+' atoms · '+Object.entries(E.composition(c.structure)).map(([e,n])=>e+' '+n.toLocaleString()).join(' · '),card);
  const controls=node('div',null,card);controls.className='controls';
  button(controls,'Duplicate',()=>{if(cases.length>=80)return status('At most 80 structures.',true);cases.push({label:c.label+' copy',structure:E.duplicate(c.structure),metadata:c.metadata});render()});
  if(i>0){button(controls,'Make reference',()=>{cases.splice(i,1);cases.unshift(c);render()});button(controls,'Remove',()=>{cases.splice(i,1);render()})}else if(cases.length===1)button(controls,'Remove',()=>{cases.splice(i,1);render()});
  const det=node('details',null,card);node('summary','Add an atom',det);const p=node('div',null,det);p.className='subpanel';
  const fields=node('div',null,p);fields.className='grid';const el=field(fields,'Element','text',''),mass=field(fields,'Mass (amu)','number','');
  const coords=['x','y','z'].map(k=>field(fields,k+' (Å)','number',''));
  const msg=node('p','',p);msg.className='muted';
  const masses={};for(const v of cases)for(const t of Object.values(v.structure.types))masses[t.element]=t.mass;
  el.oninput=()=>{const e=el.value.trim(),m=masses[e]??window.DLGeometry?.masses?.[e];mass.value=m??''};
  if(c.metadata?.geometry==='bulk')for(const f of ['oct','tet'])button(p,f==='oct'?'Find octahedral site':'Find tetrahedral site',()=>{try{const xyz=E.idealSite(c.structure,c.metadata,f,boundary());coords.forEach((v,i)=>v.value=xyz[i].toFixed(10));msg.textContent='Vacant ideal site located.'}catch(e){msg.textContent=e.message}});
  button(p,'Insert atom',()=>{try{if(!mass.value||coords.some(x=>!x.value))throw Error('Enter mass and all three coordinates.');E.insert(c.structure,el.value.trim(),Number(mass.value),coords.map(x=>Number(x.value)),boundary());render()}catch(e){msg.textContent=e.message}});
 });
 $('mapping').textContent=cases.length?'Shared model species: '+[...new Set(cases.flatMap(c=>Object.values(c.structure.types).map(t=>t.element)))].sort().join(', '):'';
 $('continue').disabled=busy||cases.length<2||!file;
 if(cases.length>=2&&file)status('Ready to compile '+cases.length+' independent relaxations.');
}
async function fromFile(f,metadata){return {label:f.name.replace(/\.[^.]+$/,''),structure:E.parse(await f.text(),metadata),metadata}}
$('upload').onchange=async e=>{try{const next=await Promise.all([...e.target.files].map(f=>fromFile(f,{})));if(cases.length+next.length>80)throw Error('At most 80 structures.');cases.push(...next);render()}catch(e){status(e.message,true)}finally{e.target.value=''}};
$('current').onclick=async()=>{try{if(cases.length>=80)throw Error('At most 80 structures.');cases.push(await fromFile(current.data,current.metadata));if(cases.length===1&&current.metadata?.pbc?.length===3)current.metadata.pbc.forEach((p,i)=>$('b'+'xyz'[i]).value=p?'p':'f');render()}catch(e){status(e.message,true)}};
$('potential').onchange=e=>{file=e.target.files[0]||null;if(file?.name.toLowerCase().endsWith('.yace'))$('style').value='pace';$('potentialName').textContent=file?'Selected: '+file.name:'';render()};
$('continue').onclick=async()=>{busy=true;render();try{SFStage.assert();const saved=await DLStore.get();const settings={relax,ftol:Number($('ftol').value),maxiter:Number($('iter').value),maxeval:Number($('eval').value),ptol:Number($('ptol').value)};
 const p=E.compile(cases,file,await file.text(),$('style').value,boundary(),settings);
 p.id=DLPackageId();p.schema_version=1;p.metadata={geometry:cases[0].metadata?.geometry,parent:cases[0].metadata?.parent,count:p.design.structure.atom_count,pbc:boundary().map(x=>x==='p'),typeMap:Object.fromEntries(Object.entries(p.design.structure.atom_types).map(([i,v])=>[i,v.element]))};p.configuration_origin='Energy comparison';p.job=saved?.job||null;
 // Preserve the unmodified editable sources in this stage's own IndexedDB slot.
 p.energyDraft={cases:structuredClone(cases),settings,boundary:boundary()};SFStage.setNEB(null);SFStage.invalidate();await DLStore.put(p);SF.write('pendingGeometry',false);SF.clean();location.href=SF.href('jobs');
 }catch(e){status(e.message,true);busy=false;$('continue').disabled=false}};
function DLPackageId(){return crypto.randomUUID?crypto.randomUUID():String(Date.now())}
(async()=>{try{SFStage.assert();current=await DLStore.get();$('current').disabled=!current?.data;$('source').textContent=current?.data?'Current structure: '+current.data.name:'No current structure. Import data files or transfer from a lab.';
 const old=current?.energyDraft;if(current?.energyComparison&&current?.compiled&&old){cases.push(...old.cases);old.boundary.forEach((v,i)=>$('b'+'xyz'[i]).value=v);setRelax(old.settings.relax);for(const [id,k] of [['ftol','ftol'],['iter','maxiter'],['eval','maxeval'],['ptol','ptol']])$(id).value=old.settings[k]}
 const prior=current?.design?.potential?.manual?{manual:current.design.potential.manual,files:current.potentialFiles}:current?.draftDesign?.potential?.manual?{manual:current.draftDesign.potential.manual,files:current.draftPotentialFiles}:(await DLStore.getStageDefaults()).potential;
 if(prior&&['pace','eam/alloy','eam/fs','adp'].includes(prior.manual.pair_style)&&prior.files?.length===1&&prior.files[0].size){file=prior.files[0];$('style').value=prior.manual.pair_style;$('potentialName').textContent='Reusing '+file.name}
 render()}catch(e){status(e.message,true)}})();
})();
