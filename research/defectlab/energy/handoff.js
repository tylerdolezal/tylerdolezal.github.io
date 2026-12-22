/* Isolate energy comparison cases from the active simulation draft. */
(function(root){
'use strict';
const base=new URL('../',document.currentScript.src),q=new URLSearchParams(location.search),token=q.get('energyCase');
const context=root.SFStage, key=context?.requested?context.token():'active';
const validToken=t=>typeof t==='string'&&/^[a-zA-Z0-9-]{8,100}$/.test(t);
function db(){return new Promise((resolve,reject)=>{const r=indexedDB.open('simsForge-energy:'+base.pathname,1);r.onupgradeneeded=()=>r.result.createObjectStore('drafts');r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error)})}
async function tx(mode,fn){context?.assert();const d=await db();return new Promise((res,rej)=>{const t=d.transaction('drafts',mode),s=t.objectStore('drafts');let result;try{fn(s,v=>result=v)}catch(e){t.abort();rej(e)}t.oncomplete=()=>{d.close();res(result)};t.onabort=t.onerror=()=>{d.close();rej(t.error||Error('Energy workspace storage failed'))}})}
const get=()=>tx('readonly',(s,done)=>{const r=s.get(key);r.onsuccess=()=>done(r.result)});
const put=d=>tx('readwrite',s=>s.put(d,key));
function href(path){return context?.valid?context.href(path):new URL(path,base).href}
function launch(lab,id){const u=new URL(href(lab+'/index.html'));u.searchParams.set('energyCase',id);return u.href}
async function receive(p){if(!validToken(token))throw Error('Invalid energy comparison case.');await tx('readwrite',s=>{const r=s.get(key);r.onsuccess=()=>{const d=r.result;if(!d||d.pending?.id!==token||!p?.data){s.transaction.abort();return}d.returned={id:token,data:p.data,metadata:p.metadata,mcSiteManifest:p.mcSiteManifest};s.put(d,key)}})}
root.SFEnergyHandoff={get,put,launch,href,active:validToken(token),receive};
if(validToken(token)){
 if(root.SF){const transfer=root.SF.transfer,oldHref=root.SF.href;root.SF.transfer=async p=>receive(p);root.SF.href=p=>p==='simulation'?href('energy/index.html'):oldHref(p)}
 document.addEventListener('DOMContentLoaded',()=>{const main=document.querySelector('main');if(!main)return;const p=document.createElement('p'),a=document.createElement('a');a.href=href('energy/index.html');a.textContent='← Return to Energy Comparison';p.append(a,document.createTextNode(' · Your other configurations are preserved.'));main.prepend(p);for(const el of document.querySelectorAll('#next,.continue-link'))if(el.textContent.includes('Simulation Designer'))el.textContent='Add configuration to Energy Comparison →';});
}
})(globalThis);
