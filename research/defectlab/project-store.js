window.DLStore = (() => {
const name = 'DefectLab:'+new URL('../',location.href).pathname;
// Use URL presence, not successful validation, to prevent invalid guided links
// from silently falling through to the ordinary active project.
const requested=new URLSearchParams(location.search).get('qs');
const neb=new URLSearchParams(location.search).get('neb');
const slot=requested!==null?'quickstart:'+requested:neb!==null?'diffusion-neb:'+neb:'active';
function open(){return new Promise((resolve,reject)=>{const r=indexedDB.open(name,1);r.onupgradeneeded=()=>r.result.createObjectStore('project');r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error);});}
async function tx(mode,fn){const db=await open();return new Promise((resolve,reject)=>{const t=db.transaction('project',mode),s=t.objectStore('project');let result;try{fn(s,v=>result=v)}catch(e){t.abort();reject(e)}t.oncomplete=()=>{db.close();resolve(result)};t.onabort=t.onerror=()=>{db.close();reject(t.error||Error('Storage transaction failed'))};});}
return {putNEB:p=>requested!==null||!p||!/^[a-z0-9-]{12,80}$/.test(p.id)?Promise.reject(Error('Invalid NEB project.')):tx('readwrite',s=>s.put(p,'diffusion-neb:'+p.id)),get:()=>tx('readonly',(s,done)=>{const r=s.get(slot);r.onsuccess=()=>done(r.result)}),put:p=>tx('readwrite',s=>s.put(p,slot)),clear:()=>tx('readwrite',s=>s.delete(slot)),
 getDiffusion:()=>requested!==null?Promise.resolve(null):tx('readonly',(s,done)=>{const r=s.get('diffusion-handoff');r.onsuccess=()=>done(r.result)}),
 putDiffusion:p=>requested!==null?Promise.reject(Error('Open Custom Build to use diffusionLab.')):tx('readwrite',s=>s.put(p,'diffusion-handoff'))};})();
