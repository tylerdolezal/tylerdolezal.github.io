/* One reusable worker and a bounded session cache. No calculation starts until
   requested by an analysis control. Cancellation only replaces a busy worker. */
(function(root){
'use strict';
function createClient(){
 let worker=null,active=null,queue=[];
 function stop(){worker?.terminate();worker=null;}
 function finish(job,error,value,replace=false){
  if(active!==job)return;
  clearTimeout(job.timer);active=null;if(replace)stop();
  if(error)job.reject(error);else job.resolve(value);
  next();
 }
 function next(){
  if(active||!queue.length)return;
  const job=active=queue.shift();
  try{
   if(!worker)worker=new Worker('statistics-worker.js?v=4');
   const w=worker;
   w.onmessage=({data})=>{if(worker===w)finish(job,data.error?Error(data.error):null,data);};
   w.onerror=e=>{if(worker!==w)return;if(active===job)finish(job,Error(e.message||'Statistics worker failed.'),null,true);else if(!active)stop();};
   job.timer=setTimeout(()=>finish(job,Error('Statistics calculation timed out. Try a smaller retained interval.'),null,true),120000);
   w.postMessage(job.data,job.transfer);
   // Transfer buffers are detached; do not retain input histories in the queue.
   job.data=job.transfer=null;
  }catch(e){finish(job,e,null,true);}
 }
 function cancelled(){const e=Error('Statistics calculation cancelled.');e.name='AbortError';return e;}
 function submit(data,transfer=[]){
  let job;const promise=new Promise((resolve,reject)=>{job={resolve,reject,data,transfer};queue.push(job);});
  const cancel=()=>{if(active===job)finish(job,cancelled(),null,true);else{const i=queue.indexOf(job);if(i>=0){queue.splice(i,1);job.reject(cancelled());}}};
  next();return {promise,cancel};
 }
 function cancelAll(){
  const waiting=queue;queue=[];for(const j of waiting)j.reject(cancelled());
  if(active)finish(active,cancelled(),null,true);
 }
 return {submit,cancelAll};
}
// Cache only results, never detached inputs or decoded histories. LRU bounds
// both the number of entries and full-resolution ACF buffers.
function createCache(maxBytes=32*1024*1024,maxEntries=64){
 const entries=new Map();let bytes=0;
 function weight(value){
  if(value==null)return 0;if(ArrayBuffer.isView(value))return value.byteLength;
  if(typeof value==='object')return Object.values(value).reduce((n,v)=>n+weight(v),64);
  return typeof value==='string'?value.length*2:8;
 }
 function get(key){const e=entries.get(key);if(!e)return undefined;entries.delete(key);entries.set(key,e);return e.value;}
 function put(key,value){const n=weight(value);if(n>maxBytes)return;if(entries.has(key)){bytes-=entries.get(key).bytes;entries.delete(key);}
  entries.set(key,{value,bytes:n});bytes+=n;while(bytes>maxBytes||entries.size>maxEntries){const k=entries.keys().next().value;bytes-=entries.get(k).bytes;entries.delete(k);}}
 return {get,put};
}
const api={...createClient(),createClient,createCache};
root.SFStatisticsClient=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
