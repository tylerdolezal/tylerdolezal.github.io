window.DLStore = (() => {
const name = 'DefectLab:'+new URL('../',location.href).pathname;
function open(){return new Promise((resolve,reject)=>{const r=indexedDB.open(name,1);r.onupgradeneeded=()=>r.result.createObjectStore('project');r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error);});}
async function tx(mode,fn){const db=await open();return new Promise((resolve,reject)=>{const t=db.transaction('project',mode),s=t.objectStore('project');let result;try{fn(s,v=>result=v)}catch(e){t.abort();reject(e)}t.oncomplete=()=>{db.close();resolve(result)};t.onabort=t.onerror=()=>{db.close();reject(t.error||Error('Storage transaction failed'))};});}
return {get:()=>tx('readonly',(s,done)=>{const r=s.get('active');r.onsuccess=()=>done(r.result)}),put:p=>tx('readwrite',s=>s.put(p,'active')),clear:()=>tx('readwrite',s=>s.delete('active'))};})();
