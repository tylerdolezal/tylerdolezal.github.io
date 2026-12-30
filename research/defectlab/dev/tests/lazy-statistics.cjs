const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const base=path.resolve(__dirname,'../../analyze');
class E{
 constructor(tag,txt=''){this.tagName=tag;this._text=txt??'';this.children=[];this.style={};this.attrs={};this.value='';this.isConnected=true;}
 get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
 set textContent(v){this._text=String(v);this.children=[];}
 append(...a){this.children.push(...a);}replaceChildren(...a){this.children=a;this._text='';}
 setAttribute(k,v){this.attrs[k]=v;}addEventListener(){}checkValidity(){return true;}
 querySelector(t){return find(this,t);}
}
function find(n,t,txt){if(n.tagName===t&&(txt===undefined||n.textContent===txt))return n;for(const c of n.children){const a=find(c,t,txt);if(a)return a;}return null;}
const mk=(t,v)=>new E(t,v),button=(s,fn)=>Object.assign(mk('button',s),{onclick:fn}),heading=(s,d)=>{const n=mk('div');n.append(mk('h3',s),mk('p',d));return n;};
const table=(h,r)=>mk('table',JSON.stringify([h,r])),select=(title,opts,v)=>({l:mk('label',title),s:Object.assign(mk('select'),{value:v})});
const tools={make:mk,fmt:x=>String(x??'—'),plus:x=>String(x?.mean??'—'),button,heading,table,select,metric:(a,b)=>mk('div',a+' '+b),lineChart:t=>mk('figure',t),tile:t=>{const d=mk('details',t),body=mk('div');d.append(body);return {d,body};},csroPanel:()=>{},palette:['#123'],csvCell:x=>x};
global.window=global;global.document={createElementNS:(_,t)=>mk(t)};
require('../../analyze/replica-results.js');const S=require('../../analyze/sgc-results.js'),K=require('../../src/knowledge.js'),client=require('../../analyze/statistics-client.js');require('../../analyze/statistics-view.js');
global.SFReplicaView={tools,clear:()=>client.cancelAll()};
let creations=0,calls=0,terminations=0;
global.Worker=class{
 constructor(){creations++;const ctx=this.ctx=vm.createContext({postMessage:data=>queueMicrotask(()=>{if(!this.dead)this.onmessage({data});}),importScripts:()=>vm.runInContext(fs.readFileSync(path.join(base,'statistics.js'),'utf8'),ctx)});vm.runInContext(fs.readFileSync(path.join(base,'statistics-worker.js'),'utf8'),ctx);}
 postMessage(data){calls++;this.ctx.onmessage({data});}terminate(){terminations++;this.dead=true;}
};
function condition(id){
 const c={id,temperature_K:600,delta_mu_eV:{1:0,2:.1}},n=4000,N=100,s={kind:'sgc_transmute',active_types:[1,2],reference_type:1,active_atom_count:N,atom_count:N,temperature_K:600,delta_mu_eV:c.delta_mu_eV};
 const rows=Array.from({length:3},(_,j)=>{let seed=j+1;const a=Float64Array.from({length:n+1},()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return 35+(seed%11);}),compAt=(t,x)=>t===1?a[x]:100-a[x],late=fn=>{let z=0;for(let x=n/2+1;x<=n;x++)z+=fn(x);return z/(n/2);};
  return {id:'R0'+(j+1),eligible:true,status:'Complete',result:{summary:{...s,seed:j+1},n,compAt,countAt:compAt,late,diagnostics:()=>({pass:true,potentialRange:0,compositionRange:.1,acceptanceChange:0}),energy:a,potential:a,families:{sgc:{accepted:new Uint32Array(n+1),attempts:new Uint32Array(n+1)}},acceptance:()=>50}};
 });
 const h='a'.repeat(64),energy_model={family:'LAMMPS',pair_style:'eam/alloy',files:['x.eam'],atom_type_mapping:['Ni','Cu'],fingerprints:{'configuration/structure.data':h,'sims_file/potential.mod':h,'sims_file/initialize.in':h,'potentials/x.eam':h}};
 return {mode:'known',study_intent:'discovery',c,s,rows,valid:rows,system:{typeMap:{1:'Ni',2:'Cu'},atomCount:N,geometry:'bulk',boundary:['p','p','p']},study:{energy_model,exportId:'fixture'}};
}
test('actual SGC dashboard imports without statistics, upgrades evidence on demand, caches across condition selection',async()=>{
 const a=condition('C001'),b=condition('C002'),set={mode:'known',conditions:[a.c,b.c]},records=[];
 const origRead=S.read;S.read=async(_,c)=>({... (c.id===a.c.id?a:b)});
 global.SFKnowledge={...K,saveQuiet:p=>records.push(Promise.resolve(p)),knownCapture:()=>p=>records.push(Promise.resolve(p))};require('../../analyze/sgc-view.js');
 const root=mk('div'),before=calls;await SFSGCView.render(set,root,()=>true);
 assert.equal(calls,before);assert.equal(creations,0);assert.equal(records.length,2);
 const basic=await records[0];assert.equal(K.confidence(basic).level,1);
 assert(root.textContent.includes('Production correlation not calculated'));
 await find(root,'button','Calculate production correlation').onclick();assert.equal(calls,before+1);assert.equal(creations,1);
 const enriched=await records.at(-1);assert.equal(K.confidence(enriched).level,2);assert.equal(K.candidates([basic,enriched],enriched.model,{temperature_K:600,reference_type:1,active_types:[1,2]}).length,1);
 assert(root.textContent.includes('Chemical susceptibility'));
 await find(root,'button','Calculate statistics').onclick();assert.equal(calls,before+2);assert.equal(creations,1);
 await find(root,'button','Calculate statistics').onclick();assert.equal(calls,before+2);
 await find(root,'button','Calculate population covariance').onclick();assert.equal(calls,before+3);
 await find(root,'button','Calculate population covariance').onclick();assert.equal(calls,before+3);
 function card(n,id){if(n.tagName==='button'&&n.textContent.startsWith(id+' ·'))return n;for(const c of n.children){const x=card(c,id);if(x)return x;}}
 await card(root,'C002').onclick();assert(root.textContent.includes('Production correlation not calculated'));
 await card(root,'C001').onclick();assert(root.textContent.includes('Chemical susceptibility'));
 await find(root,'button','Calculate statistics').onclick();assert.equal(calls,before+3);assert.equal(creations,1);
 const root2=mk('div');await SFSGCView.render(set,root2,()=>true);assert(root2.textContent.includes('Chemical susceptibility'));assert.equal(calls,before+3);
 S.read=origRead;
});
test('single reusable worker handles queue, cancellation and error recovery; cache has LRU budget',async()=>{
 const orig=global.Worker;let made=0;const w=[];
 global.Worker=class{constructor(){made++;w.push(this);}postMessage(v){this.v=v;}terminate(){this.dead=true;}};
 try{
  const c=client.createClient(),a=c.submit({a:1}),b=c.submit({a:2});assert.equal(made,1);assert.equal(w[0].v.a,1);
  w[0].onmessage({data:{ok:1}});assert.deepEqual(await a.promise,{ok:1});assert.equal(w[0].v.a,2);
  w[0].onmessage({data:{ok:2}});assert.deepEqual(await b.promise,{ok:2});assert.equal(made,1);
  const d=c.submit({a:3}),e=c.submit({a:4}),rejected=assert.rejects(d.promise,{name:'AbortError'});d.cancel();await rejected;assert(w[0].dead);assert.equal(made,2);
  w[0].onmessage({data:{wrong:true}});w[1].onmessage({data:{error:'bad input'}});await assert.rejects(e.promise,/bad input/);
  const f=c.submit({a:5});w[1].onmessage({data:{ok:5}});assert.deepEqual(await f.promise,{ok:5});assert.equal(made,2);
  const g=c.submit({a:6}),h=c.submit({a:7}),r1=assert.rejects(g.promise,{name:'AbortError'}),r2=assert.rejects(h.promise,{name:'AbortError'});c.cancelAll();await Promise.all([r1,r2]);assert(w[1].dead);
  const cache=client.createCache(1024,2);cache.put('a',new Float64Array(10));cache.put('b',new Float64Array(10));cache.get('a');cache.put('c',new Float64Array(10));assert.equal(cache.get('b'),undefined);assert(cache.get('a'));cache.put('huge',new Float64Array(1024));assert.equal(cache.get('huge'),undefined);
 }finally{global.Worker=orig;}
});

test('known capture coalesces exact bare records atomically and never downgrades enriched observations',async()=>{
 const d=condition('C001'),q=S.summarize(d),bare=await K.known(d,q);
 d.correlatedEvidence=await S.correlatedSummary(d);const rich=await K.known(d,q);
 const map=new Map();let reads=0,upgrades=0;
 const storage={all:async()=>{reads++;return [...map.values()];},put:async r=>map.set(r.id,r),upgrade:async(r,base)=>{upgrades++;map.set(r.id,r);map.delete(base);}};
 const save=K.knownCapture(storage);await save(bare);assert(map.has(bare.id));await save(rich);assert(!map.has(bare.id));assert(map.has(rich.id));await save(bare);assert.equal(map.size,1);assert.equal(reads,1);assert.equal(upgrades,1);
 const reimport=K.knownCapture(storage);await reimport(bare);assert.equal(map.size,1);assert(map.has(rich.id));assert.equal(reads,2);
});
