const {test}=require('node:test'),assert=require('node:assert/strict');
global.window=global;
require('../../analyze/scientific-history.js');
require('../../analyze/replica-results.js');
const G=require('../../analyze/gc-results.js');
function file(path,value){const s=typeof value==='string'?value:JSON.stringify(value);return {name:path.split('/').at(-1),resultsRelativePath:path,size:s.length,text:async()=>s};}
function fixture(kind='fixed_site_gcmc',seed=4){
 const hybrid=kind!=='fixed_site_gcmc',sgc=kind.includes('sgc'),canonical=kind.includes('hybrid_c_');
 const summary={schema:'simsforge.mc-stage-summary.v1',history_schema:'simsforge.mc-state-history.v1',move_trace:'history.csv.gz',kind,id:'001',seed,attempts:4,temperature_K:600,host_atoms:4,initial_catalog_sites:2,final_catalog_sites:2,interstitial_type:3,initial_interstitials:0,final_interstitials:1,mu_eV:-2,initial_energy_eV:-20,final_energy_eV:-21,accepted_insertions:1,accepted_deletions:0,rejected_hard_conflicts:0,final_occupancy:[{site_id:'A'}],gc_sampling:'static',site_catalog_sha256:'catalog',element_by_type:{1:'Fe',2:'Co',3:'O'}};
 const header=hybrid?'attempt,decision,state_E_eV,move_family,old_type,proposed_type,proposal,site_id':'attempt,decision,state_E_eV,proposal,site_id';
 let lines;
 if(!hybrid)lines=['1,accepted,-21,insert,A','2,rejected,,delete,A','3,rejected,,insert,B','4,rejected,,delete,A'];
 else {
  Object.assign(summary,{atom_count:4,type_populations_initial:{1:2,2:2},type_populations_final:{1:2,2:2},gc_move_fraction:.5,gcmc_attempts:2});
  if(sgc)Object.assign(summary,{active_types:[1,2],reference_type:1,delta_mu_eV:{1:0,2:.1},active_atom_count:4,spectator_atom_count:0,accepted_transmutations:0,rejected_transmutations:canonical?1:2,sgc_attempts:canonical?1:2});
  if(canonical)Object.assign(summary,{swap_types:[1,2],swap_move_fraction:.5,accepted_swaps:0,rejected_swaps:sgc?1:2,canonical_attempts:sgc?1:2,unavailable_swaps:0});
  lines=['1,accepted,-21,gcmc,,,insert,A',canonical?'2,rejected,,canonical,1,2,swap,':'2,rejected,,sgc,1,2,transmute,','3,rejected,,gcmc,,,delete,A',sgc?'4,rejected,,sgc,1,2,transmute,':'4,rejected,,canonical,1,2,swap,'];
 }
 return {summary,history:[header,...lines].join('\n')};
}
test('all four GC ensembles route to the condition dashboard and retain exact occupancy',async()=>{
 for(const kind of ['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc']){
  const files=[];for(let i=1;i<=2;i++){const f=fixture(kind,i),p='results/replicas/R0'+i+'/mc_001/';files.push(file(p+'summary.json',f.summary),file(p+'history.csv',f.history),file(p+'csro_pairs.csv','example'));}
  const {sets,remaining}=await G.discover(files);assert.equal(sets.length,1);assert.equal(sets[0].kind,'gc-dashboard');assert.equal(remaining.length,2);
  const d=await G.read(sets[0],sets[0].conditions[0]);assert.equal(d.valid.length,2,JSON.stringify(d.rows.map(r=>r.note)));
  assert.equal(G.occupancy(d.valid[0].result,4),1);assert.equal(d.valid[0].result.potential[4],kind.includes('sgc')?-19.2:-19);
  assert.equal(d.rows[0].source.get('csro_pairs.csv').name,'csro_pairs.csv');
 }
});
test('matrix keeps conditions distinct and shows missing replicas',async()=>{
 const f=fixture(),root='results/',base=root+'conditions/C001/replicas/R01/mc_001/';f.summary.reservoir_reference={concentration:10,unit:'ppm'};
 const m={schema:'simsforge.gc-study.v1',stageId:'001',replicas:2,conditions:[{id:'C001',temperature_K:600,concentration:10,unit:'ppm'},{id:'C002',temperature_K:900,concentration:10,unit:'ppm'}]};
 const {sets}=await G.discover([file(root+'gc-study.json',m),file(base+'summary.json',f.summary),file(base+'history.csv',f.history)]);
 assert.equal(sets.length,1);assert.equal(sets[0].conditions.length,2);
 const a=await G.read(sets[0],sets[0].conditions[0]);assert.deepEqual(a.rows.map(r=>r.status),['Verified','Missing']);
 const b=await G.read(sets[0],sets[0].conditions[1]);assert.equal(b.valid.length,0);
});
test('legacy raw GC history is reduced only after checking exact transitions',()=>{
 const {summary}=fixture();delete summary.history_schema;summary.move_trace='moves.csv.gz';
 const raw='attempt,decision,state_E_eV,proposal,site_id,N_before,N_after,delta_E_eV\n1,accepted,-21,insert,A,0,1,-1\n2,rejected,-21,delete,A,1,1,1\n3,rejected,-21,insert,B,1,1,1\n4,rejected,-21,delete,A,1,1,1\n';
 assert.equal(G.parse(raw,summary).verified,true);
 assert.throws(()=>G.parse(raw.replace('2,rejected,-21','2,rejected,-20'),summary),/transition disagrees/);
});
test('GC panel reuses SGC chart and correlation primitives, with no scalar reads before CSRO opens',async()=>{
 class E{
  constructor(tag,text=''){this.tag=tag;this.textContent=text??'';this.children=[];this.style={};this.isConnected=true;this.value='';}
  append(...a){this.children.push(...a);}replaceChildren(...a){this.children=a;}
 }
 const make=(...a)=>new E(...a),titles=[];let stats=0,csro=0;
 global.SFReplicaView={tools:{make,fmt:x=>String(x??'—'),plus:x=>String(x?.mean??'—'),button:make,table:make,heading:make,metric:make,tile:(t)=>{titles.push(t);return {d:make('details',t),body:make('div')};},select:(l,options,v)=>({l:make('label',l),s:Object.assign(make('select'),{value:v})}),csroPanel:()=>csro++,lineChart:(title)=>make('figure',title)}};
 global.SFSGCResults={stats:global.SFReplicaResults.stats};require('../../analyze/sgc-view.js');
 global.SFStatisticsView={mc:()=>stats++};
 require('../../analyze/gc-view.js');
 const f=fixture('hybrid_c_sgc_gcmc'),base='results/mc_001/',{sets}=await G.discover([file(base+'summary.json',f.summary),file(base+'history.csv',f.history)]);
 const d=await G.read(sets[0],sets[0].conditions[0]);global.SFGCView.panel(d,make('div'),{});
 assert.deepEqual(titles,['Simulation Statistics & Health','Thermodynamic histories','Composition & chemical potentials']);assert.equal(stats,1);assert.equal(csro,1);
});
