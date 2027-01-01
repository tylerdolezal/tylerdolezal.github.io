'use strict';
(()=>{
const $=id=>document.getElementById(id),E=SFEnergy,H=SFEnergyHandoff,cases=[],relationships=[],stacks=[];let current=null,file=null,busy=false,pending=null,loaded=false,queue=Promise.resolve();
const uid=()=>crypto.randomUUID?crypto.randomUUID():Date.now()+'-'+Math.random().toString(36).slice(2);
const node=(tag,txt,parent)=>{const x=document.createElement(tag);if(txt!=null)x.textContent=txt;if(parent)parent.append(x);return x};
const button=(p,label,fn)=>{const b=node('button',label,p);b.type='button';b.className='secondary';b.onclick=fn;return b};
const status=(message,error=false)=>{$('status').textContent=message;$('status').className=error?'error':''};
const isMLIP=()=>['mace','chgnet','emt'].includes($('style').value);
const modelOptional=()=>['chgnet','emt'].includes($('style').value);
function backend(){const style=$('style').value;return {schema:'simsforge.backend.v1',engine:style==='mace'?$('energyEngine').value:'ase',potential:style,device:'cpu',optimizer:'FIRE',head:$('energyHead').value.trim(),trustedCheckpoint:$('energyTrusted').checked,modelName:$('energyCHGNetModel').value};}
function refreshBackend(){const m=isMLIP(),style=$('style').value;$('energyMLIP').hidden=!m;$('energyMace').hidden=style!=='mace';$('energyCHGNet').hidden=style!=='chgnet';$('energyEngine').disabled=style!=='mace';if(style!=='mace')$('energyEngine').value='ase';$('potential').disabled=modelOptional();}
const settings=()=>({relax:'fixed',ftol:Number($('ftol').value),maxiter:Number($('iter').value),maxeval:Number($('eval').value),ptol:Number($('ptol').value)});
const persist=()=>{if(!loaded)return Promise.resolve();const d=structuredClone({cases,relationships,stacks,material:material(),file,style:$('style').value,backend:isMLIP()?backend():null,settings:settings(),pending});queue=queue.catch(()=>{}).then(()=>H.put(d));queue.catch(e=>status('Could not save workspace: '+e.message,true));return queue};
function defaults(c,old){c.uid=c.uid||uid();c.boundary=c.boundary||c.metadata?.pbc?.map(p=>p?'p':'f')||old?.boundary||['p','p','p'];c.relax=c.relax||old?.settings?.relax||(c.metadata?.geometry==='bulk'?'iso':'fixed');if(c.boundary.some(x=>x!=='p')||c.metadata?.frozen_atom_ids?.length)c.relax='fixed';return c}
let fieldId=0;function field(p,label,type,value){const d=node('div',null,p);const l=node('label',label,d);const i=node('input',null,d);l.htmlFor=i.id='ec-field-'+(++fieldId);i.type=type;i.value=value;if(type==='number')i.step='any';return i}
function select(p,label,opts,value,fn){const l=node('label',label,p),s=node('select',null,l);for(const [v,t] of opts){const o=node('option',t,s);o.value=v}s.value=value;s.onchange=()=>fn(s.value);return s}
function refreshRelationships(){const host=$('relationships');host.replaceChildren();if(cases.length<2){node('p','Add at least two configurations.',host);return}SFEnergyRelationships.editor(host,cases.map(c=>({id:c.uid,label:c.label,counts:E.composition(c.structure),atom_count:c.structure.atoms.length,geometry:c.metadata?.geometry,boundary:c.boundary})),relationships,{preview:true,onChange:persist})}

const material=()=>({host:$('stackHost').value,solute:$('stackSolute').value,parent:$('stackParent').value,a:Number($('stackA').value),ratio:Number($('stackRatio').value)});
function choices(){const m=material();for(const [id,opts] of [['stackPlane',DLGeometry.surfaces[m.parent].map(p=>[p.id,p.label])],['stackGB',PolyLab.catalog.filter(p=>p.parent===m.parent).map(p=>[p.id,p.id])]]){const el=$(id),old=el.value;el.replaceChildren();for(const [v,t] of opts){const o=node('option',t,el);o.value=v}if(opts.some(x=>x[0]===old))el.value=old}}
function same(a,b){return JSON.stringify(a.structure)===JSON.stringify(b.structure)&&JSON.stringify(a.boundary)===JSON.stringify(b.boundary)&&a.relax===b.relax&&JSON.stringify(a.metadata?.frozen_atom_ids||[])===JSON.stringify(b.metadata?.frozen_atom_ids||[])&&a.freeze===b.freeze}
function generateStack(kind){
 const m=material(),G=DLGeometry, mass=G.masses[m.host],sm=G.masses[m.solute];if(!mass||!(m.a>0&&m.ratio>0))throw Error('Choose a host and positive lattice parameters.');if(m.solute&&(!sm||m.host===m.solute))throw Error('Choose a distinct solute.');if(['insertion','adsorption','segregation'].includes(kind)&&!sm)throw Error('Select a solute for this preset.');
 const pending=[],get=c=>{const old=[...cases,...pending].find(x=>same(x,c));if(old){if(c.presetRepeats&&!old.presetRepeats)old.presetRepeats=c.presetRepeats;if(c.gbModel&&!old.gbModel)old.gbModel=c.gbModel;return old}c.stackOwned=true;pending.push(c);return c};
 const make=(mode,n=5)=>{const g=G.generate({mode,parent:m.parent,a:m.a,ratio:m.ratio,nx:n,ny:n,nz:n,plane:$('stackPlane').value,layers:20,frozen:0,vacuum:15,composition:{[m.host]:100},seed:42});return defaults({presetRepeats:n,label:m.host+' '+(mode==='bulk'?'bulk':$('stackPlane').value+' slab'),structure:E.parse(g.data(),g.metadata),metadata:g.metadata})};
 const bulk=()=>get(make('bulk')),slab=()=>get(make('slab',8));
 const gb=()=>{const g=PolyLabFrame.preset({...PolyLabFrame.presetDefaults(m.parent),presetId:$('stackGB').value,a:m.a,cOverA:m.ratio});return get(defaults({gbModel:g,label:m.host+' '+$('stackGB').value,metadata:g.metadata,structure:{b:Object.fromEntries(['x','y','z'].map((k,i)=>[k,[g.bounds.lo[i],g.bounds.hi[i]]])),types:{1:{element:m.host,mass}},atoms:g.atoms.map((a,i)=>({id:i+1,type:1,p:[a.x,a.y,a.z],image:[0,0,0]}))}}))};
 const decorate=(c,site)=>{const d=structuredClone(c);d.uid=uid();d.label=c.label+' + '+m.solute;let p;if(site==='oct'||site==='tet')p=E.idealSite(d.structure,d.metadata,site,d.boundary);else if(site==='surface'||site==='gb'){const options=siteOptions(c,site);if(!options.length)throw Error('No candidate sites found.');p=options[0].p;d.stackSite=options[0].key}else throw Error('Choose a grain boundary site manually.');E.insert(d.structure,m.solute,sm,p,d.boundary);return get(d)};
 const reservoir=()=>{const bond={H:.74,N:1.10,O:1.21,F:1.42,Cl:1.99,Br:2.28,I:2.67}[m.solute],n=bond?2:1;return get(defaults({label:n===2?m.solute+'2 molecule':'Isolated '+m.solute+' (review reservoir)',structure:E.reference(m.solute,sm,n,30,bond||1.5),metadata:{geometry:n===2?'molecule':'atom',pbc:[false,false,false]},boundary:['f','f','f'],relax:'fixed'}))};
 let r,used,name;
 if(kind==='gb'||kind==='surface'){const a=kind==='gb'?gb():slab(),b=bulk();used=[b,a];name=kind==='gb'?'Grain boundary energy':'Surface energy';r={kind,name:name+' · '+a.label,a:a.uid,b:b.uid,axis:kind==='gb'?'y':'z',interfaces:2}}
 else if(kind==='insertion'||kind==='adsorption'){const b=kind==='insertion'?get(make('bulk',8)):slab(),a=decorate(b,kind==='insertion'?$('stackSite').value:'surface'),c=reservoir();used=[b,a,c];name=kind==='insertion'?'Solution energy':'Adsorption energy';r={kind,name:name+' · '+a.label,a:a.uid,b:b.uid,c:c.uid}}
 else if(kind==='segregation'){const b=gb(),d=get(make('bulk',8)),a=decorate(b,'gb'),c=decorate(d,$('stackSite').value);used=[b,a,d,c];name='Segregation energy';r={kind,name:name+' · '+a.label,a:a.uid,b:b.uid,c:c.uid,d:d.uid}} else throw Error('Unknown stack.');
 if(cases.length+pending.length>80)throw Error('At most 80 unique configurations.');
 SFEnergyRelationships.terms([...cases,...pending].map(c=>({id:c.uid,counts:E.composition(c.structure),atom_count:c.structure.atoms.length,geometry:c.metadata?.geometry,boundary:c.boundary})),r);
 cases.push(...pending);relationships.push(r);stacks.push({id:uid(),name:r.name,ids:used.map(c=>c.uid),kind,relationshipName:r.name,relationship:structuredClone(r),solute:m.solute});render();
}

const siteCache=new WeakMap();
function siteOptions(c,kind){if(!c)throw Error('Missing clean configuration.');const cached=siteCache.get(c);if(cached&&cached.kind===kind)return cached.options;const save=options=>{siteCache.set(c,{kind,options});return options};
 if(kind==='surface'){
 const n=c.presetRepeats;if(!n)throw Error('Site selection requires the original generated slab.');
 const model={metadata:c.metadata,dims:['x','y','z'].map(k=>c.structure.b[k][1]-c.structure.b[k][0]),atoms:c.structure.atoms.map(a=>({p:a.p,element:c.structure.types[a.type].element,fixed:false}))};
 const sites=SFAdsorption.scan(model,{repeats:[n,n],height_A:1.8,surface:'upper'}).sites,unique=new Map();for(const v of sites)if(!unique.has(v.kind))unique.set(v.kind,{key:v.kind,label:SFAdsorption.labels[v.kind]||v.kind,p:v.position_A});return save([...unique.values()]);
 }
 if(!c.gbModel)throw Error('Site selection requires the original generated bicrystal. Add a new matching preset to restore its geometry.');
 const sites=PolyLabInterstitial.scan(c.gbModel,{ignorePbcGb:true,bulk:false}).sites,unique=new Map();
 for(const v of sites.sort((a,b)=>b.clearance_A-a.clearance_A)){const key=v.clearance_A.toFixed(2);if(!unique.has(key))unique.set(key,{key,label:'Clearance '+key+' Å',p:v.position_A})}return save([...unique.values()]);
}
function referenced(id){return stacks.some(st=>st.ids.includes(id))||relationships.some(r=>['a','b','c','d'].some(k=>r[k]===id)||r.weights?.[id]);}
function prune(ids){for(const id of ids){const i=cases.findIndex(c=>c.uid===id);if(i>=0&&cases[i].stackOwned&&!referenced(id))cases.splice(i,1)}}
function deleteStack(st){const i=stacks.indexOf(st);if(i<0)return;stacks.splice(i,1);const r=relationships.findIndex(r=>st.relationship&&JSON.stringify(r)===JSON.stringify(st.relationship));if(r>=0)relationships.splice(r,1);prune(st.ids);render()}
function changeSite(st,key){
 const r=st.relationship,clean=cases.find(c=>c.uid===r.b),old=cases.find(c=>c.uid===r.a),kind=st.kind==='adsorption'?'surface':'gb';
 const site=siteOptions(clean,kind).find(v=>v.key===key);if(!site)throw Error('Site unavailable.');
 const d=structuredClone(clean);d.uid=uid();d.label=clean.label+' + '+st.solute+' ('+site.label+')';d.stackOwned=true;d.stackSite=key;E.insert(d.structure,st.solute,DLGeometry.masses[st.solute],site.p,d.boundary);
 const existing=cases.find(c=>same(c,d));if(!existing&&cases.length>=80)throw Error('At most 80 structures.');const next=existing||d;if(!existing)cases.push(d);
 const actual=relationships.find(v=>JSON.stringify(v)===JSON.stringify(r));if(actual)actual.a=next.uid;else relationships.push({...r,a:next.uid});st.relationship.a=next.uid;st.ids=st.ids.map(id=>id===old.uid?next.uid:id);prune([old.uid]);render();
}

function drawStacks(){const p=$('stackList');p.replaceChildren();for(const st of stacks){const ids=st.ids.filter(id=>cases.some(c=>c.uid===id));if(!ids.length)continue;const d=node('div',null,p);d.className='case';node('h3',st.name,d);button(d,'Delete stack',()=>deleteStack(st));if(st.relationship&&['adsorption','segregation'].includes(st.kind)){try{const clean=cases.find(c=>c.uid===st.relationship.b),decorated=cases.find(c=>c.uid===st.relationship.a);const opts=siteOptions(clean,st.kind==='adsorption'?'surface':'gb');select(d,'Initial site',opts.map(v=>[v.key,v.label]),decorated?.stackSite||opts[0]?.key,v=>{try{changeSite(st,v)}catch(e){status(e.message,true)}})}catch(e){node('p',e.message,d)}}for(const id of ids){const c=cases.find(x=>x.uid===id);node('p',c.label+' · '+c.structure.atoms.length+' atoms'+(stacks.filter(x=>x.ids.includes(id)).length>1?' · shared reference':''),d)}button(d,'Duplicate configurations',()=>{if(cases.length+ids.length>80)return status('At most 80 structures.',true);const copies=ids.map(id=>({...structuredClone(cases.find(c=>c.uid===id)),uid:uid(),stackOwned:true,label:cases.find(c=>c.uid===id).label+' copy'}));cases.push(...copies);const map=Object.fromEntries(ids.map((id,i)=>[id,copies[i].uid]));const r=st.relationship?structuredClone(st.relationship):null;if(r){r.name+=' copy';for(const k of ['a','b','c','d'])if(r[k])r[k]=map[r[k]];relationships.push(r)}stacks.push({id:uid(),name:st.name+' copy',ids:copies.map(c=>c.uid),kind:st.kind,solute:st.solute,relationship:r?structuredClone(r):null});render()})}}
for(const [id,def] of [['stackHost','Fe'],['stackSolute','']]){if(id==='stackSolute'){const o=node('option','None (pure host)',$ (id));o.value=''}for(const e of Object.keys(DLGeometry.masses)){const o=node('option',e,$(id));o.value=e}$(id).value=def;$(id).onchange=()=>{updateSoluteButtons();persist()}}
$('stackParent').onchange=()=>{choices();persist()};for(const id of ['stackA','stackRatio','stackPlane','stackGB','stackSite'])$(id).onchange=persist;
for(const b of document.querySelectorAll('[data-stack]'))b.onclick=()=>{const msg=$('stackStatus');msg.className='muted';msg.textContent='Generating '+b.textContent.replace('＋','').trim()+'…';b.disabled=true;setTimeout(()=>{try{generateStack(b.dataset.stack);msg.textContent='Stack added successfully.'}catch(e){msg.className='error';msg.textContent=e.message;status(e.message,true)}finally{b.disabled=false;updateSoluteButtons()}},20)};choices();

function updateSoluteButtons(){for(const b of document.querySelectorAll('[data-stack]'))if(['insertion','adsorption','segregation'].includes(b.dataset.stack)){b.disabled=!$('stackSolute').value;b.title=b.disabled?'Select a solute first':''}}
function render(){refreshBackend();
 updateSoluteButtons();
 drawStacks();
 const host=$('cases');host.replaceChildren();
 cases.forEach((c,i)=>{
  const card=node('article',null,host);card.className='case';node('h3',i===0?'Reference · C001':'Configuration '+String(i+1).padStart(3,'0'),card);
  const name=node('input',null,card);name.value=c.label;name.setAttribute('aria-label','Configuration '+(i+1)+' name');name.onchange=()=>{c.label=name.value;refreshRelationships();persist()};
  node('p',c.structure.atoms.length.toLocaleString()+' atoms · '+Object.entries(E.composition(c.structure)).map(([e,n])=>e+' '+n.toLocaleString()).join(' · '),card);
  node('p',[c.metadata?.parent,c.metadata?.geometry||'Imported cell',c.boundary.join(' '),c.relax==='iso'?'Zero-pressure cell':'Fixed cell'].filter(Boolean).join(' · '),card).className='muted';
  const controls=node('div',null,card);controls.className='controls';
  button(controls,'Duplicate',()=>{if(cases.length>=80)return status('At most 80 structures.',true);cases.push({...structuredClone(c),uid:uid(),label:c.label+' copy'});render()});
  if(i>0)button(controls,'Make reference',()=>{cases.splice(i,1);cases.unshift(c);render()});
  button(controls,'Remove',()=>{if(relationships.some(r=>['a','b','c','d'].some(k=>r[k]===c.uid)||r.weights?.[c.uid])&&!confirm('Remove this configuration and its planned relationships?'))return;for(let j=relationships.length-1;j>=0;j--)if(['a','b','c','d'].some(k=>relationships[j][k]===c.uid)||relationships[j].weights?.[c.uid])relationships.splice(j,1);cases.splice(i,1);render()});
  const det=node('details',null,card);node('summary','Boundary & relaxation',det);const b=node('div',null,det);b.className='triple';
  for(const [j,k] of ['X','Y','Z'].entries())select(b,k,[['p','Periodic'],['f','Fixed'],['m','Min shrink'],['s','Shrink']],c.boundary[j],v=>{c.boundary[j]=v;if(v!=='p')c.relax='fixed';render()});
  select(det,'Cell relaxation',[['fixed','Fixed cell'],['iso','Isotropic · zero pressure']],c.relax,v=>{if(v==='iso'&&(c.boundary.some(x=>x!=='p')||c.metadata?.frozen_atom_ids?.length&&c.freeze!==false)){status('Isotropic relaxation requires three periodic axes and no frozen atoms.',true);render();return}c.relax=v;render()});
  if(c.metadata?.frozen_atom_ids?.length)select(det,'Frozen atoms',[['yes','Preserve lab constraints'],['no','Relax all atoms']],c.freeze===false?'no':'yes',v=>{c.freeze=v==='yes';if(c.freeze)c.relax='fixed';render()});
  const edit=node('details',null,card);node('summary','Add an atom',edit);const p=node('div',null,edit);p.className='subpanel';const fields=node('div',null,p);fields.className='grid';const el=field(fields,'Element','text',''),mass=field(fields,'Mass (amu)','number',''),coords=['x','y','z'].map(k=>field(fields,k+' (Å)','number',''));const msg=node('p','',p);msg.className='muted';
  const masses={};for(const v of cases)for(const t of Object.values(v.structure.types))masses[t.element]=t.mass;
  el.oninput=()=>{const e=el.value.trim();mass.value=masses[e]??window.DLGeometry?.masses?.[e]??''};
  if(c.metadata?.geometry==='bulk')for(const f of ['oct','tet'])button(p,f==='oct'?'Find octahedral site':'Find tetrahedral site',()=>{try{const xyz=E.idealSite(c.structure,c.metadata,f,c.boundary);coords.forEach((v,i)=>v.value=xyz[i].toFixed(10));msg.textContent='Vacant ideal site located.'}catch(e){msg.textContent=e.message}});
  const sites=c.mcSiteManifest?.sites;if(Array.isArray(sites)&&sites.length){const valid=sites.map((s,i)=>({p:s.position_A??s.position??s.xyz,id:i,label:s.family??s.kind??'Site'})).filter(s=>Array.isArray(s.p)&&s.p.length===3&&s.p.every(Number.isFinite));if(valid.length)select(p,'Saved site catalog',[['','Choose a site'],...valid.slice(0,5000).map(s=>[String(s.id),s.label+' '+(s.id+1)])],'',v=>{const s=valid.find(s=>String(s.id)===v);if(s)coords.forEach((x,i)=>x.value=s.p[i])})}
  button(p,'Insert atom',()=>{try{if(!mass.value||coords.some(x=>!x.value))throw Error('Enter mass and all three coordinates.');E.insert(c.structure,el.value.trim(),Number(mass.value),coords.map(x=>Number(x.value)),c.boundary);render()}catch(e){msg.textContent=e.message}});
  const rebuild=node('details',null,card);node('summary','Replace from a lab',rebuild);for(const [lab,label] of [['standard','crystalLab'],['slablab','slabLab'],['polylab','polyLab'],['builder','disloLab']])button(rebuild,label,()=>launch(lab,c.uid));
 });
 const plus=button(host,'＋ Add configuration',()=>{$('launcher').hidden=!$('launcher').hidden;if(!$('launcher').hidden)$('launcher').scrollIntoView({block:'nearest'})});plus.className='addcase';
 $('mapping').textContent=cases.length?'Shared model species: '+[...new Set(cases.flatMap(c=>Object.values(c.structure.types).map(t=>t.element)))].sort().join(', '):'';
 $('continue').disabled=busy||cases.length<2||(!file&&!modelOptional()); $('comparePotentials').disabled=busy||cases.length<2;
 if(!busy)status(cases.length>=2&&(file||modelOptional())?'Ready to compile '+cases.length+' independent relaxations.':'Add at least two configurations and a potential.');
 refreshRelationships();persist();
}
async function launch(lab,replace=null){try{if(!replace&&cases.length>=80)throw Error('At most 80 structures.');pending={id:uid(),replace};await persist();location.href=H.launch(lab,pending.id)}catch(e){status(e.message,true)}}
for(const b of document.querySelectorAll('[data-lab]'))b.onclick=()=>launch(b.dataset.lab);
async function fromFile(f,metadata,mcSiteManifest){return defaults({label:f.name==='structure.data'&&metadata?.geometry?[metadata.parent,metadata.geometry].filter(Boolean).join(' '):f.name.replace(/\.[^.]+$/,''),structure:E.parse(await f.text(),metadata),metadata,mcSiteManifest})}
$('upload').onchange=async e=>{try{const next=await Promise.all([...e.target.files].map(f=>fromFile(f,{})));if(cases.length+next.length>80)throw Error('At most 80 structures.');cases.push(...next);render()}catch(e){status(e.message,true)}finally{e.target.value=''}};
$('current').onclick=async()=>{try{if(cases.length>=80)throw Error('At most 80 structures.');cases.push(await fromFile(current.data,current.metadata,current.mcSiteManifest));render()}catch(e){status(e.message,true)}};
const massMap=window.DLGeometry?.masses??{H:1.008,N:14.007,O:15.999,F:18.998,Cl:35.45};
for(const e of Object.keys(massMap)){const o=node('option',e,$('molElement'));o.value=e}$('molElement').value='O';
$('molElement').onchange=()=>{$('molBond').value=({H:.74,N:1.10,O:1.21,F:1.42,Cl:1.99,Br:2.28,I:2.67})[$('molElement').value]??1.5};
$('molCount').onchange=()=>{$('molBond').disabled=$('molCount').value==='1'};
$('molecule').onclick=()=>{$('molForm').hidden=!$('molForm').hidden};
$('addMol').onclick=()=>{try{if(cases.length>=80)throw Error('At most 80 structures.');const e=$('molElement').value,n=Number($('molCount').value);cases.push(defaults({label:n===2?e+'2 molecule':'Isolated '+e,structure:E.reference(e,massMap[e],n,Number($('molBox').value),Number($('molBond').value)),metadata:{geometry:n===2?'molecule':'atom',pbc:[false,false,false]},boundary:['f','f','f'],relax:'fixed'}));$('molForm').hidden=true;render()}catch(e){status(e.message,true)}};
$('potential').onchange=e=>{file=e.target.files[0]||null;if(file&&/\.(model|pt)$/i.test(file.name))$('style').value='mace';if(file?.name.toLowerCase().endsWith('.yace'))$('style').value='pace';$('potentialName').textContent=file?'Selected: '+file.name:'';render()};
for(const id of ['style','energyEngine','energyHead','energyTrusted','energyCHGNetModel'])$(id).onchange=()=>{if(modelOptional())file=null;render();};for(const id of ['ftol','iter','eval','ptol'])$(id).onchange=persist;
$('comparePotentials').onclick=async()=>{if(busy||cases.length<2)return;busy=true;$('comparePotentials').disabled=true;$('continue').disabled=true;try{SFStage.assert();await persist();await SFPotential.launch('energy',structuredClone({cases,relationships,stacks,material:material(),settings:settings()}),SFPotential.prior($('style').value,file?[file]:[]))}catch(e){status(e.message,true);busy=false;$('comparePotentials').disabled=false;$('continue').disabled=cases.length<2||(!file&&!modelOptional())}};
$('continue').onclick=async()=>{busy=true;$('continue').disabled=true;try{SFStage.assert();const saved=await DLStore.get(),s=settings(),p=E.compile(cases,file,isMLIP()?'':await file.text(),$('style').value,cases[0].boundary,s,isMLIP()?backend():null);
 const map=Object.fromEntries(cases.map((c,i)=>[c.uid,p.energyComparison.cases[i].id]));
 p.energyComparison.manifest.relationships=relationships.map(r=>{const v=structuredClone(r);for(const k of ['a','b','c','d'])if(v[k])v[k]=map[v[k]];if(v.weights)v.weights=Object.fromEntries(Object.entries(v.weights).filter(([,n])=>n!==0).map(([id,n])=>[map[id],n]));SFEnergyRelationships.terms(p.energyComparison.manifest.cases,v);return v});
 p.id=uid();p.schema_version=1;p.metadata={geometry:cases[0].metadata?.geometry,parent:cases[0].metadata?.parent,count:p.design.structure.atom_count,pbc:cases[0].boundary.map(x=>x==='p'),typeMap:Object.fromEntries(Object.entries(p.design.structure.atom_types).map(([i,v])=>[i,v.element]))};if(isMLIP())p.compiled={schema_version:6,files:await SFMLIPJob.compile(p)};p.configuration_origin='Energy comparison';p.job=saved?.job||(await DLStore.getStageDefaults()).job||null;
 p.energyDraft={cases:structuredClone(cases),settings:s,boundary:cases[0].boundary,relationships:structuredClone(relationships),stacks:structuredClone(stacks),material:material()};pending=null;await persist();SFStage.setNEB(null);SFStage.invalidate();await DLStore.put(p);SF.write('pendingGeometry',false);SF.clean();location.href=SF.href('jobs');
 }catch(e){status(e.message,true);busy=false;$('continue').disabled=false}};
(async()=>{try{SFStage.assert();current=await DLStore.get();$('current').disabled=!current?.data;$('source').textContent=current?.data?'Current structure: '+current.data.name:'Build a new structure or import existing atomic data.';
 const draft=await H.get(),old=draft||current?.energyDraft;if(old){stacks.push(...(old.stacks||[]).map(st=>{if(!st.relationship){const r=(old.relationships||[]).find(r=>r.name===st.name&&['a','b','c','d'].filter(k=>r[k]).every(k=>st.ids.includes(r[k])));if(r)st.relationship=structuredClone(r)}return st}));if(old.material){for(const [id,k] of [['stackHost','host'],['stackSolute','solute'],['stackParent','parent'],['stackA','a'],['stackRatio','ratio']])if(old.material[k]!=null)$(id).value=old.material[k];choices()}cases.push(...old.cases.map(c=>defaults(c,old)));relationships.push(...(old.relationships||[]));for(const [id,k] of [['ftol','ftol'],['iter','maxiter'],['eval','maxeval'],['ptol','ptol']])if(old.settings?.[k]!=null)$(id).value=old.settings[k];file=old.file||null;if(old.style)$('style').value=old.style;if(old.backend){$('energyEngine').value=old.backend.engine;$('energyHead').value=old.backend.head||'';$('energyTrusted').checked=old.backend.trustedCheckpoint===true;$('energyCHGNetModel').value=old.backend.modelName||'0.3.0';}}
 if(draft?.returned&&draft.returned.id===draft.pending?.id){const r=draft.returned,c=await fromFile(r.data,r.metadata,r.mcSiteManifest),i=cases.findIndex(x=>x.uid===draft.pending.replace);if(i>=0)cases[i]={...c,uid:cases[i].uid,label:cases[i].label};else cases.push(c)}
 const prior=current?.design?.potential?.manual?{manual:current.design.potential.manual,files:current.potentialFiles}:current?.draftDesign?.potential?.manual?{manual:current.draftDesign.potential.manual,files:current.draftPotentialFiles}:(await DLStore.getStageDefaults()).potential;
 if(!file&&prior&&['pace','eam/alloy','eam/fs','adp'].includes(prior.manual.pair_style)&&prior.files?.length===1&&prior.files[0].size){file=prior.files[0];$('style').value=prior.manual.pair_style}
 $('potentialName').textContent=file?'Selected: '+file.name:'';loaded=true;render();if(!cases.length)$('launcher').hidden=false;
 }catch(e){status(e.message,true)}})();
})();
