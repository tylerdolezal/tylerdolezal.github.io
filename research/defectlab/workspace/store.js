/* Metadata is small and synchronous for existing Labs; atomic payloads live in IndexedDB.
   The v1 stage planner is never rewritten. */
(function(root){
'use strict';
const M=root.SFWorkspaceModel;
let savedRaw=null,projects=[],loaded=false;
function read(){loaded=false;const raw=localStorage.getItem(M.KEY);const list=JSON.parse(raw||'[]');if(!Array.isArray(list)||new Set(list.map(p=>p.id)).size!==list.length)throw Error('Invalid stored workspaces; no changes made.');list.forEach(M.validate);savedRaw=raw;projects=list;loaded=true;return M.clone(list);}
function save(next){if(!loaded||localStorage.getItem(M.KEY)!==savedRaw)throw Error('Workspace changed in another tab or could not be read. Reload before saving.');next.forEach(M.validate);if(new Set(next.map(p=>p.id)).size!==next.length)throw Error('Duplicate project ID.');const raw=JSON.stringify(next);localStorage.setItem(M.KEY,raw);savedRaw=raw;projects=M.clone(next);}
function update(p){const list=M.clone(projects),i=list.findIndex(x=>x.id===p.id);if(i<0)throw Error('Project no longer exists.');p.updated=M.now();list[i]=p;save(list);return M.clone(p);}
function insert(p){if(projects.some(x=>x.id===p.id))throw Error('Project already exists; existing work was not overwritten.');save([...projects,p]);return M.clone(p);}
const rootURL=new URL('../',document.currentScript.src);
function open(){return new Promise((resolve,reject)=>{const req=indexedDB.open('simsforge:workspace-assets:'+rootURL.pathname,1);req.onupgradeneeded=()=>req.result.createObjectStore('structures');req.onsuccess=()=>resolve(req.result);req.onerror=()=>reject(req.error);});}
async function transaction(mode,fn){const d=await open();return new Promise((resolve,reject)=>{const t=d.transaction('structures',mode);let r;try{r=fn(t.objectStore('structures'))}catch(e){t.abort();reject(e)}t.oncomplete=()=>{d.close();resolve(r?.result)};t.onabort=t.onerror=()=>{d.close();reject(t.error||Error('Structure storage failed.'));};});}
const key=(p,s)=>p+':'+s;
const get=(p,s)=>transaction('readonly',store=>store.get(key(p,s)));
const put=(p,s,payload)=>transaction('readwrite',store=>store.add(payload,key(p,s)));
const remove=(p,s)=>transaction('readwrite',store=>store.delete(key(p,s)));
async function addAsset(p,record,payload){
 const next=M.clone(p);next.structures.push(record);M.validate(next);await M.verified(record,payload);await put(p.id,record.id,payload);
 try{return update(next)}catch(e){await remove(p.id,record.id);throw e;}
}
function encode(buffer){const bytes=new Uint8Array(buffer);let text='';for(let i=0;i<bytes.length;i+=32768)text+=String.fromCharCode(...bytes.subarray(i,i+32768));return btoa(text);}
function decode(text){if(typeof text!=='string'||text.length>Math.ceil(M.MAX_FILE/3)*4)throw Error('Invalid encoded asset.');const bytes=atob(text);return Uint8Array.from(bytes,c=>c.charCodeAt(0));}
async function exportBundle(p){
 M.validate(p);const assets=[];let total=0;
 for(const r of p.structures){if((total+=r.bytes)>M.MAX_BUNDLE*0.65)throw Error('Project is too large for the initial portable JSON format.');const a=await M.verified(r,await get(p.id,r.id));assets.push({id:r.id,base64:encode(await a.data.arrayBuffer()),metadata:a.metadata,sites:a.sites,siteName:a.siteName});}
 const blob=new Blob([JSON.stringify({schema:'simsforge.workspace-bundle.v1',project:{...p,builds:[]},assets},null,2)],{type:'application/json'});if(blob.size>M.MAX_BUNDLE)throw Error('Project bundle exceeds 128 MiB.');return blob;
}
async function importBundle(file){
 if(file.size>M.MAX_BUNDLE)throw Error('Project bundle exceeds 128 MiB.');
 const obj=JSON.parse(await file.text()),p=M.validate(obj.project);if(obj.schema!=='simsforge.workspace-bundle.v1'||!Array.isArray(obj.assets)||obj.assets.length!==p.structures.length||new Set(obj.assets.map(a=>a.id)).size!==obj.assets.length)throw Error('Invalid workspace bundle.');
 if(projects.some(x=>x.id===p.id))throw Error('Project already exists; no overwrite.');
 const payloads=[];for(const r of p.structures){const a=obj.assets.find(x=>x.id===r.id);if(!a)throw Error('Missing structure asset.');const payload={data:new File([decode(a.base64)],r.filename,{type:'text/plain'}),metadata:a.metadata??null,sites:a.sites??null,siteName:a.siteName??''};await M.verified(r,payload);payloads.push([r.id,payload]);}
 const installed=[];try{for(const [s,payload] of payloads){await put(p.id,s,payload);installed.push(s);}return insert(p);}catch(e){for(const s of installed)await remove(p.id,s);throw e;}
}
root.SFWorkspaceStore={read,save,update,insert,get,addAsset,exportBundle,importBundle};
})(globalThis);
