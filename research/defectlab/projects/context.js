/* Optional scientific context on the existing v1 project plan. No project-ID or schema migration. */
(function(root){
'use strict';
const M=root.SFWorkspaceModel??(typeof module==='object'?require('../workspace/model.js'):null);
const STYLES={EAM:['eam/alloy','eam/fs','hybrid/overlay eam/alloy eam/fs','eam','adp'],MEAM:['meam'],'ACE / PACE':['pace']};
const MAX_FILE=256*1024*1024,MAX_SET=512*1024*1024;
const empty=()=>({elements:[],families:[],methods:[],models:[]});
const validId=x=>typeof x==='string'&&/^[a-zA-Z0-9_-]{1,100}$/.test(x);
const allowed=(v,a)=>Array.isArray(v)&&new Set(v).size===v.length&&v.every(x=>a.includes(x));
const safeName=x=>typeof x==='string'&&x.length>0&&x.length<=255&&!/[\\/\x00-\x1f]/.test(x)&&!['.','..'].includes(x);
function validate(c){
 if(c===undefined)return;
 if(!c||!allowed(c.elements,M.ELEMENTS)||!allowed(c.families,M.FAMILIES)||!allowed(c.methods,M.METHODS)||!Array.isArray(c.models)||c.models.length>100)throw Error('Invalid project scientific context.');
 const ids=new Set();
 for(const m of c.models){
  if(!m||!validId(m.id)||ids.has(m.id)||typeof m.title!=='string'||!m.title.trim()||m.title.length>160||!M.FAMILIES.includes(m.family)||typeof m.pairStyle!=='string'||(m.pairStyle&&!(STYLES[m.family]||[]).includes(m.pairStyle))||!Array.isArray(m.files)||m.files.length>12)throw Error('Invalid project potential record.');
  ids.add(m.id);const names=new Set();let bytes=0;
  for(const f of m.files){if(!f||!safeName(f.name)||names.has(f.name)||!Number.isSafeInteger(f.size)||f.size<1||f.size>MAX_FILE||!(/^[a-f0-9]{64}$/.test(f.sha256)))throw Error('Invalid potential file descriptor.');names.add(f.name);bytes+=f.size;}
  if(bytes>MAX_SET)throw Error('Potential file set exceeds 512 MiB.');
 }
 return c;
}
function familyFor(style){return Object.keys(STYLES).find(f=>STYLES[f].includes(style))||null;}
function suggested(p,summaries=[]){
 if(p?.scientificContext)return structuredClone(validate(p.scientificContext));
 const elements=[...new Set(summaries.flatMap(s=>String(s.chemistry||'').split(/[\s,·–—-]+/)).filter(e=>M.ELEMENTS.includes(e)))];
 const families=[...new Set(summaries.map(s=>familyFor(s.pairStyle)).filter(Boolean))];
 return {...empty(),elements,families};
}
async function buildModel({title,family,pairStyle='',files=[]}){
 title=title.trim()||files.map(f=>f.name).join(', ').slice(0,160);
 if(!title)throw Error('Name the parameterization or choose files.');
 if(!Array.isArray(files)||files.length>12||files.some(f=>!(f instanceof Blob)||!safeName(f.name)||!f.size||f.size>MAX_FILE)||new Set(files.map(f=>f.name)).size!==files.length||files.reduce((a,f)=>a+f.size,0)>MAX_SET)throw Error('Choose up to 12 distinct, nonempty files, up to 256 MiB per file / 512 MiB total.');
 const m={id:crypto.randomUUID(),title,family,pairStyle,files:[]};
 for(const f of files)m.files.push({name:f.name,size:f.size,sha256:await M.hash(f)});
 validate({...empty(),models:[m]});return m;
}
async function verifyFiles(model,files){
 if(!Array.isArray(files)||files.length!==model.files.length)throw Error('Saved potential payload is unavailable. Re-add the original files in Project settings.');
 for(const [i,f] of files.entries()){const d=model.files[i];if(!(f instanceof Blob)||f.name!==d.name||f.size!==d.size||await M.hash(f)!==d.sha256)throw Error('Saved potential file identity does not match '+d.name+'. Re-add the original file.');}
 return files;
}
const api={ELEMENTS:M.ELEMENTS,FAMILIES:M.FAMILIES,METHODS:M.METHODS,STYLES,empty,validate,familyFor,suggested,buildModel,verifyFiles,validId};
root.SFProjectContext=api;if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
