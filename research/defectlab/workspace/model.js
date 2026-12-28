/* Project-level scientific objects. No dependency on the execution engine. */
(function(root){
'use strict';
const SCHEMA='simsforge.workspace.v1', KEY='simsforge:workspace:v1';
const ELEMENTS='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split(' ');
const FAMILIES=['EAM','MEAM','ACE / PACE','MACE','CHGNet','PFP','Other / custom'];
const METHODS=['Energy & relaxation','Configurational studies','Closed-ensemble MC','Reservoir-coupled MC','Molecular dynamics','Hybrid MC/MD','Transition pathways'];
const LABS={standard:'CrystalLab',polylab:'PolyLab',slablab:'SlabLab',builder:'DisloLab'};
const MAX_FILE=64*1024*1024, MAX_BUNDLE=128*1024*1024;
const fail=m=>{throw Error(m)}, assert=(v,m)=>{if(!v)fail(m)}, now=()=>new Date().toISOString();
const id=prefix=>prefix+'-'+crypto.randomUUID();
const isId=(v,p)=>typeof v==='string'&&new RegExp('^'+p+'-[a-f0-9-]{36}$','i').test(v);
const str=(v,n=2000)=>typeof v==='string'&&v.length<=n;
const name=v=>str(v,160)&&v.trim().length>0;
const date=v=>str(v,40)&&Number.isFinite(Date.parse(v));
const unique=(a,allowed)=>Array.isArray(a)&&new Set(a).size===a.length&&a.every(x=>allowed.includes(x));
const digest=v=>typeof v==='string'&&/^[0-9a-f]{64}$/.test(v);
const clone=x=>structuredClone(x);
function settings(x){
 assert(name(x.title)&&str(x.objective),'Project requires a name (up to 160 characters).');
 assert(unique(x.elements,ELEMENTS)&&unique(x.families,FAMILIES)&&unique(x.methods,METHODS),'Invalid scientific context.');
 return {title:x.title.trim(),objective:x.objective.trim(),elements:[...x.elements],families:[...x.families],methods:[...x.methods]};
}
function create(x){const t=now();return {schema:SCHEMA,id:id('wp'),...settings(x),created:t,updated:t,presets:[],potentials:[],structures:[],investigations:[],builds:[]};}
function domainCheck(p,elements){assert(elements.every(x=>p.elements.includes(x)), 'Extend the project chemical domain to include: '+elements.filter(x=>!p.elements.includes(x)).join(', ')+'.');}
function composition(x,actual=false){
 assert(x&&typeof x==='object'&&!Array.isArray(x)&&Object.keys(x).length>0,'Specify a composition.');
 const a=Object.entries(x);assert(a.every(([e,n])=>ELEMENTS.includes(e)&&Number.isFinite(n)&&n>0&&(!actual||Number.isSafeInteger(n))),'Invalid composition.');
 const sum=a.reduce((s,[,n])=>s+n,0);assert(actual?Number.isSafeInteger(sum):Math.abs(sum-100)<1e-6,actual?'Invalid atom count.':'Composition must total 100 at%.');return sum;
}
function validate(p){
 assert(p?.schema===SCHEMA&&isId(p.id,'wp')&&date(p.created)&&date(p.updated),'Invalid project manifest.');settings(p);
 for(const k of ['presets','potentials','structures','investigations','builds'])assert(Array.isArray(p[k])&&p[k].length<=1000,'Invalid '+k+' collection.');
 const ids=new Set();function object(x,prefix){assert(x&&isId(x.id,prefix)&&!ids.has(x.id)&&name(x.title)&&date(x.created),'Invalid or duplicate '+prefix+' record.');ids.add(x.id);}
 for(const x of p.presets){object(x,'wc');composition(x.composition);domainCheck(p,Object.keys(x.composition));assert(str(x.note),'Invalid preset note.');}
 for(const x of p.potentials){object(x,'wm');assert(FAMILIES.includes(x.family)&&str(x.version,160)&&unique(x.elements,ELEMENTS)&&str(x.note),'Invalid potential record.');}
 for(const x of p.structures){object(x,'ws');assert(x.version===1&&str(x.filename,255)&&digest(x.sha256)&&digest(x.contextSha256)&&Number.isSafeInteger(x.bytes)&&x.bytes>0&&x.bytes<=MAX_FILE&&str(x.origin,300)&&str(x.geometry,160),'Invalid structure record.');assert(composition(x.composition,true)===x.atomCount,'Atom count mismatch.');domainCheck(p,Object.keys(x.composition));if(x.declaredElements!==undefined){assert(unique(x.declaredElements,ELEMENTS)&&Object.keys(x.composition).every(e=>x.declaredElements.includes(e)),'Invalid declared atom types.');domainCheck(p,x.declaredElements);}assert(x.parentId===null||p.structures.some(y=>y.id===x.parentId&&ids.has(y.id)&&y.id!==x.id),'Invalid structure lineage.');}
 for(const x of p.investigations){object(x,'wi');assert(str(x.objective)&&(!x.method||METHODS.includes(x.method))&&x.status==='planned'&&Array.isArray(x.dependencies)&&x.dependencies.every(d=>p.investigations.some(y=>y.id===d&&ids.has(y.id)&&y.id!==x.id)),'Invalid investigation.');assert(x.structureId===null||p.structures.some(s=>s.id===x.structureId),'Missing structure reference.');assert(x.potentialId===null||p.potentials.some(s=>s.id===x.potentialId),'Missing potential reference.');assert(x.presetId===null||p.presets.some(s=>s.id===x.presetId),'Missing chemistry preset.');}
 for(const x of p.builds){object(x,'wb');assert(Object.hasOwn(LABS,x.lab),'Invalid construction session.');}
 return p;
}
function addPreset(p,title,values,note=''){const x={id:id('wc'),title:title.trim(),composition:clone(values),note,created:now()};p.presets.push(x);return x;}
function addPotential(p,title,family,version,elements,note=''){const x={id:id('wm'),title:title.trim(),family,version:version.trim(),elements:[...elements],note,created:now()};p.potentials.push(x);return x;}
function addInvestigation(p,x){const v={id:id('wi'),title:x.title.trim(),objective:x.objective||'',method:x.method||'',structureId:x.structureId||null,potentialId:x.potentialId||null,presetId:x.presetId||null,status:'planned',dependencies:[],created:now()};p.investigations.push(v);return v;}
function addBuild(p,lab){const x={id:id('wb'),title:LABS[lab]+' construction',lab,created:now()};p.builds.push(x);return x;}
function compatibility(p,i){const issues=[];const s=p.structures.find(x=>x.id===i.structureId),m=p.potentials.find(x=>x.id===i.potentialId);if(!s)issues.push('Select or construct a structure.');if(!i.method)issues.push('Select a method.');if(!m)issues.push('Assign a potential parameterization.');else if(!m.version||!m.elements.length)issues.push('Potential version or supported chemistry is not declared.');if(m&&s){const missing=(s.declaredElements||Object.keys(s.composition)).filter(e=>!m.elements.includes(e));if(missing.length)issues.push('Potential chemistry does not declare '+missing.join(', ')+'.');}if(m&&i.method==='Reservoir-coupled MC'&&s){const future=p.elements.filter(e=>!(s.declaredElements||Object.keys(s.composition)).includes(e));if(future.length)issues.push('Declare any additional evolving species in the Designer only if needed.');}return issues;}
/* Read only the orthogonal atomic format accepted by the existing designer.
   Count actual atoms, not merely labels in metadata or zero-population types. */
function inspectData(text,metadata=null){
 let n=0,t=0,section='',rows=0;const masses=new Map(),counts=new Map(),ids=new Set(),bounds={};
 for(const raw of text.split(/\r?\n/).slice(1)){
  const [value,comment='']=raw.split('#',2),line=value.trim();if(!line)continue;
  const a=line.split(/\s+/);let mt;
  if((mt=line.match(/^(\d+) atoms$/))){n=Number(mt[1]);continue}
  if((mt=line.match(/^(\d+) atom types$/))){t=Number(mt[1]);continue}
  if(a.length===4&&/^[xyz]lo$/.test(a[2])&&a[3]===a[2][0]+'hi'){bounds[a[2][0]]=[+a[0],+a[1]];continue}
  assert(!/\bxy xz yz$|\bavec$|\bbvec$|\bcvec$/.test(line),'Only orthogonal cells are supported by this initial workspace.');
  if(/^[A-Za-z]/.test(line)){section=line;if(section==='Atoms')assert(!comment.trim()||comment.trim()==='atomic','Only atom_style atomic is supported.');continue}
  if(section==='Masses'){const type=+a[0],mass=+a[1],label=comment.trim();assert(Number.isSafeInteger(type)&&type>0&&!masses.has(type)&&Number.isFinite(mass)&&mass>0,'Invalid Masses entry.');masses.set(type,ELEMENTS.includes(label)?label:null);}
  if(section==='Atoms'){const atom=+a[0],type=+a[1];assert([5,8].includes(a.length)&&Number.isSafeInteger(atom)&&atom>0&&!ids.has(atom)&&Number.isSafeInteger(type)&&type>0&&a.slice(2).every(v=>Number.isFinite(+v)),'Invalid atomic coordinate record.');ids.add(atom);counts.set(type,(counts.get(type)||0)+1);rows++;}
 }
 assert(Number.isSafeInteger(n)&&n>0&&n===rows&&Number.isSafeInteger(t)&&t>0&&masses.size===t&&[...masses.keys()].every(k=>k<=t)&&[...counts.keys()].every(k=>masses.has(k))&&['x','y','z'].every(k=>bounds[k]?.every(Number.isFinite)&&bounds[k][1]>bounds[k][0]),'Incomplete or inconsistent LAMMPS data.');
 const result={},types=[];for(const [k,label] of [...masses.entries()].sort((a,b)=>a[0]-b[0])){const declared=metadata?.atom_types?.[k],metaLabel=typeof declared==='string'?declared:declared?.element;assert(!metaLabel||ELEMENTS.includes(metaLabel),'Invalid element in metadata.');assert(!label||!metaLabel||label===metaLabel,'Element labels conflict with metadata.');const e=label||metaLabel;assert(e,'Missing element label for atom type '+k+'. Use Masses comments or matching metadata.');const v=counts.get(k)||0;types.push({id:k,element:e,count:v});if(v)result[e]=(result[e]||0)+v;}
 if(metadata?.count!==undefined)assert(metadata.count===n,'Metadata atom count disagrees with data file.');
 if(metadata?.composition){const keys=new Set([...Object.keys(metadata.composition),...Object.keys(result)]);assert([...keys].every(e=>(metadata.composition[e]||0)===(result[e]||0)),'Metadata composition disagrees with data file.');}
 return {composition:result,atomCount:n,bounds,types,declaredElements:[...new Set(types.map(t=>t.element))]};
}
async function hash(blob){return [...new Uint8Array(await crypto.subtle.digest('SHA-256',await blob.arrayBuffer()))].map(b=>b.toString(16).padStart(2,'0')).join('');}
function contextBlob(metadata,sites,siteName){return new Blob([JSON.stringify({metadata:metadata??null,sites:sites??null,siteName:siteName??''})],{type:'application/json'});}
async function asset(p,{title,data,metadata=null,sites=null,siteName='',origin='Imported',parentId=null}){
 assert(data instanceof Blob&&data.size>0&&data.size<=MAX_FILE,'Structure file must be between 1 byte and 64 MiB.');
 const parsed=inspectData(await data.text(),metadata);domainCheck(p,parsed.declaredElements);
 const record={id:id('ws'),version:1,title:title.trim(),filename:data.name||'structure.data',bytes:data.size,sha256:await hash(data),contextSha256:await hash(contextBlob(metadata,sites,siteName)),created:now(),origin,geometry:metadata?.geometry||'Imported atomic configuration',composition:parsed.composition,declaredElements:parsed.declaredElements,atomCount:parsed.atomCount,parentId};
 const payload={data,metadata:clone(metadata),sites:clone(sites),siteName};return {record,payload};
}
async function verified(record,payload){
 assert(payload?.data instanceof Blob&&payload.data.size===record.bytes&&await hash(payload.data)===record.sha256,'Structure payload missing or checksum mismatch.');
 assert(await hash(contextBlob(payload.metadata,payload.sites,payload.siteName))===record.contextSha256,'Structure metadata or candidate sites checksum mismatch.');
 const parsed=inspectData(await payload.data.text(),payload.metadata);assert(parsed.atomCount===record.atomCount&&Object.keys({...parsed.composition,...record.composition}).every(e=>parsed.composition[e]===record.composition[e]),'Structure record disagrees with payload.');if(record.declaredElements)assert(record.declaredElements.join('|')===parsed.declaredElements.join('|'),'Declared elements disagree with payload.');return payload;
}
const api={SCHEMA,KEY,ELEMENTS,FAMILIES,METHODS,LABS,MAX_FILE,MAX_BUNDLE,create,settings,validate,addPreset,addPotential,addInvestigation,addBuild,compatibility,domainCheck,inspectData,asset,verified,hash,now,id,clone};
root.SFWorkspaceModel=api;if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
