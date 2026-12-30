const assert=require('node:assert/strict'),{test}=require('node:test'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const base=path.resolve(__dirname,'../..','analyze');
// Minimal DOM and a synchronous worker adapter exercise the real chart,
// controls and message handler without a browser dependency.
class Element{
 constructor(tag,txt=''){this.tagName=tag;this._text=txt;this.children=[];this.attrs={};this.style={};this.value='';this.isConnected=true;this.events={};}
 set textContent(v){this._text=String(v);this.children=[];}get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
 append(...nodes){for(const n of nodes){n.parentNode=this;this.children.push(n);}}
 replaceChildren(...nodes){this.children=[];this._text='';this.append(...nodes);}
 add(n){this.append(n);}setAttribute(k,v){this.attrs[k]=String(v);}addEventListener(k,fn){this.events[k]=fn;}
 checkValidity(){return Number.isFinite(Number(this.value))&&Number(this.value)>=Number(this.min)&&Number(this.value)<=Number(this.max);}
 get lastChild(){return this.children.at(-1);}
}
global.window=global;global.Node=Element;global.Option=class extends Element{constructor(text,value){super('option',text);this.value=value;}};
global.document={createElement:t=>new Element(t),createElementNS:(_,t)=>new Element(t)};
global.Worker=class{
 constructor(){const ctx=this.ctx=vm.createContext({postMessage:(data)=>this.onmessage({data}),importScripts:()=>vm.runInContext(fs.readFileSync(path.join(base,'statistics.js'),'utf8'),ctx)});vm.runInContext(fs.readFileSync(path.join(base,'statistics-worker.js'),'utf8'),ctx);}
 postMessage(data){this.ctx.onmessage({data});}terminate(){}
};
for(const f of ['plot-axes','replica-results','statistics-view','replica-view'])require(path.join(base,f+'.js'));
const V=global.SFStatisticsView;
function descendants(n,p){return [n,...n.children.flatMap(c=>descendants(c,p))].filter(p);}
const find=(n,tag,txt)=>descendants(n,x=>x.tagName===tag&&(txt===undefined||x.textContent===txt))[0];
const button=(n,txt)=>find(n,'button',txt);
async function run(n,method='mc',sweep={count:4000,label:'active substitutional sites'}){
 const h=new Element('div');V.mount(h,[['energy','Energy']],()=>[{id:'R01',seed:1,first:1,stride:1,sweep,values:n},{id:'R02',seed:2,first:1,stride:1,sweep,values:n.map((x,i)=>x+Math.sin(i)*.1)}],{method,unit:method==='mc'?'attempts':'ps',cut:0});await button(h,'Calculate statistics').onclick();return h;
}
test('real controls, SVG marker and replica legend, cumulative chart, manual and full lag range',async()=>{
 const a=Float64Array.from({length:12000},(_,i)=>Math.sin(i/700)+Math.sin(i/23)*.1),h=await run(a);
 const figs=()=>descendants(h,x=>x.tagName==='figure');
 assert.equal(figs().length,2);assert.ok(figs()[0].textContent.includes('R01'));assert.ok(figs()[0].textContent.includes('R02'));
 assert.ok(descendants(figs()[0],x=>x.attrs['data-reference']==='MC truncation').length===2);
 assert.ok(descendants(figs()[0],x=>x.tagName==='line'&&x.attrs['stroke-width']==='2.5').length>0);
 const max=descendants(h,x=>x.tagName==='input').at(-1),units=descendants(h,x=>x.tagName==='select').at(-1);
 assert.ok(Number(max.value)>256);
 const before=Number(max.value);units.value='sweeps';units.onchange();assert.ok(Math.abs(Number(max.value)-before/4000)<1e-10);
 assert.ok(figs()[0].textContent.includes('Lag (sweeps)'));assert.ok(figs()[0].textContent.includes('0.')); // fractional sweep ticks
 max.value='0.01';max.onchange();assert.equal(descendants(figs()[0],x=>x.attrs['data-reference']).length,0);
 button(h,'Full range').onclick();assert.ok(Math.abs(Number(max.value)-11999/4000)<1e-10);
 button(h,'Auto range').onclick();assert.ok(Math.abs(Number(max.value)-before/4000)<1e-10);
 assert.ok(figs()[1].textContent.includes('Cumulative statistical inefficiency'));
});
test('legacy canonical move CSV retains accepted-state observations and sweep control',async()=>{
 const n=400,summary={schema:'simsforge.mc-stage-summary.v1',kind:'canonical_swap',attempts:n,atom_count:10,temperature_K:600,seed:4,initial_energy_eV:0,final_energy_eV:Math.sin(200/6),type_populations_initial:{1:5,2:5},type_populations_final:{1:5,2:5},swap_types:[1,2],accepted_swaps:200,rejected_swaps:200};
 const csv=['attempt,atom_id_1,atom_id_2,decision,state_E_eV',...Array.from({length:n},(_,j)=>{const i=j+1;return [i,1,2,i%2?'rejected':'accepted',Math.sin(Math.floor(i/2)/6)].join(',');})].join('\n');
 const q=global.SFReplicaResults.parse(csv,summary);assert(q.verified);assert.equal(q.energy[2],q.energy[3]);
 const h=await run(q.energy.slice(1),'mc',V.sweepBasis(q));
 assert.ok(h.textContent.includes('One sweep = 10 attempted moves'));assert.ok(h.textContent.includes('Cumulative statistical inefficiency'));
});
test('MD plots raw running ACF separately, with batch marker and no sweep toggle',async()=>{
 const h=await run(Float64Array.from({length:2000},(_,i)=>Math.sin(i/8)+Math.sin(i/2)),'md',null);
 assert.ok(h.textContent.includes('NOT the MD batch-means estimate'));
 assert.equal(descendants(h,x=>x.tagName==='select').length,1);
 assert.ok(descendants(h,x=>x.attrs['data-reference']==='MD batch length (not ACF cutoff)').length>0);
});

