const {test}=require('node:test'),assert=require('node:assert/strict');
require('../../analyze/statistics-view.js');
const {parsePairCSRO,pairCSRO}=global.SFStatisticsView;
const m={schema:'simsforge.mc-pair-order.v1',status:'recorded',sample_every:2,host_count:2,catalog_count:2,cutoff_A:1.5,parent:'BCC',pairs:[['interstitial-interstitial',3,3]],rows:2};
const header='attempt,family,central_type,neighbor_type,central_count,neighbor_bonds,matching_bonds,reference_count,reference_population,alpha\n';
const rows='0,interstitial-interstitial,3,3,0,0,0,0,2,\n2,interstitial-interstitial,3,3,2,2,2,2,2,0\n';
test('scalar parser checks cadence, raw counts, undefined and alpha',()=>{
 const p=parsePairCSRO(header+rows,m,2).values().next().value;
 assert.deepEqual(p.map(x=>x.y),[null,0]);
 assert.throws(()=>parsePairCSRO(header+rows.replace(',2,0\n',',2,9\n'),m,2));
 assert.throws(()=>parsePairCSRO(header+rows.replace('\n2,','\n3,'),m,2));
 assert.throws(()=>parsePairCSRO(header+rows.replace(',2,2,2,2,2,0',',2,2,3,2,2,0'),m,2));
});
test('CSRO view reads scalar file once and caches parsed observations',async()=>{
 class E {
  constructor(t,text){this.tag=t;this.textContent=text;this.children=[];this.isConnected=true;this.value='';}
  append(...a){this.children.push(...a);if(this.tag==='select'&&!this.value)this.value=a[0]?.value??'';}
  replaceChildren(...a){this.children=a;}
 }
 const make=(...a)=>new E(...a);let reads=0,charts=0;
 global.SFReplicaView={tools:{make,heading:make,button:make,save:()=>{},csvCell:x=>x,lineChart:(_,__,series)=>{charts++;assert.equal(series[0].points.at(-1).y,0);return make('chart');}}};
 const f={size:header.length+rows.length,text:async()=>{reads++;return header+rows;}};
 const row={id:'R01',source:new Map([['csro_pairs.csv',f]]),result:{summary:{attempts:2,csro_recording:m}}};
 await pairCSRO(make('div'),{},[row]);await pairCSRO(make('div'),{},[row]);
 assert.equal(reads,1);assert.equal(charts,2);
});

test('same-stage csro.csv alias is validated and sibling files are never borrowed',async()=>{
 class E{constructor(t,text){this.tag=t;this.textContent=text;this.children=[];this.isConnected=true;this.value='';}append(...a){this.children.push(...a);if(this.tag==='select'&&!this.value)this.value=a[0]?.value??'';}replaceChildren(...a){this.children=a;}}
 const make=(...a)=>new E(...a);let plots=0,reads=0;
 global.SFReplicaView={tools:{make,heading:make,button:make,save:()=>{},csvCell:x=>x,lineChart:()=>{plots++;return make('chart');}}};
 const f={size:header.length+rows.length,text:async()=>{reads++;return header+rows;}};
 const row={id:'R01',dir:'results/replicas/R01/mc_001/',source:new Map(),result:{summary:{id:'001',attempts:2,csro_recording:{...m,file:'csro_pairs.csv'}}}};
 const g={indexed:new Map([['results/replicas/R02/mc_001/csro_pairs.csv',f],[row.dir+'csro.csv',f]])};
 await pairCSRO(make('div'),g,[row]);assert.equal(plots,1);assert.equal(reads,1);
 g.indexed.delete(row.dir+'csro.csv');await pairCSRO(make('div'),g,[row]);assert.equal(plots,1);assert.equal(reads,1);
 row.source.set('csro.csv',{size:48,text:async()=> 'attempt,sweep,alpha,central_count,neighbor_fraction\n2,1,0,1,0.5'});
 await pairCSRO(make('div'),g,[row]);assert.equal(plots,1);
});
