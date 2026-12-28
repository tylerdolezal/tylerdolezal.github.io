const assert=require('node:assert/strict'),{test}=require('node:test');
const S=require('../../analyze/statistics.js');
require('../../analyze/statistics-view.js');
const V=global.SFStatisticsView;
function rng(seed){return ()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed+.5)/4294967296;};}
function ar(n,phi,seed=4){const rand=rng(seed),a=new Float64Array(n);let x=0;for(let i=0;i<n;i++){x=phi*x+Math.sqrt(-2*Math.log(rand()))*Math.cos(2*Math.PI*rand());a[i]=x;}return a;}
test('independent noise and AR(1) MC estimates',()=>{
 const iid=S.analyze(ar(50000,0));assert.ok(iid.g>.8&&iid.g<1.3);
 const r=S.analyze(ar(100000,.8));assert.ok(r.g>7&&r.g<12);assert.ok(r.ess<20000&&r.ess>8000);assert.ok(r.mcse>r.sd/Math.sqrt(r.n));assert.equal(r.status,'estimated');
 const negative=S.analyze(ar(100000,-.5));assert.ok(negative.g>.15&&negative.g<.6);assert.ok(negative.ess>negative.n);
});
test('MD batch means estimates correlated variance',()=>{const r=S.analyze(ar(100000,.8),'md');assert.ok(r.g>6&&r.g<12);assert.ok(r.mcse>0);});
test('constant and very short chains not certified',()=>{
 assert.equal(S.analyze([1,2]).ess,null);const r=S.analyze(new Float64Array(100));assert.equal(r.status,'constant');assert.equal(r.mcse,null);
 assert.throws(()=>S.analyze([1,NaN]),/nonfinite/);
});
test('rank-normalized folded split R-hat finds mean and scale disagreement',()=>{
 const a=ar(10000,.4,8),b=ar(10000,.4,9);assert.ok(S.rhat([a,b]).value<1.01);
 assert.ok(S.rhat([a,b.map(x=>x+3)]).value>1.1);assert.ok(S.rhat([a,b.map(x=>x*4)]).value>1.1);
 assert.equal(S.rhat([a]).value,null);assert.equal(S.rhat([new Float64Array(100),new Float64Array(100)]).value,null);
});
test('held states and population covariance use aligned sample cadence',()=>{
 const q={energy:[0,3,3,3,4],summary:{active_types:[1]},compAt:(t,x)=>x<3?25:50,occupancy:[{x:0,y:0},{x:2,y:1},{x:4,y:1}]};
 const o=V.history(q).find(x=>x.id==='occupancy');assert.deepEqual([0,1,2,3,4].map(o.value),[0,0,1,1,1]);
 assert.deepEqual(S.covariance([[1,2,3],[3,2,1]]),[[1,-1],[-1,1]]);
});
test('CSRO legacy sweep cadence and fractional sweep cadence',()=>{
 const q={n:25,summary:{atom_count:10,type_populations_initial:{1:5,2:5}}};
 const h='attempt,sweep,alpha,central_count,neighbor_fraction\n';
 assert.deepEqual(V.parseCSRO(h+'10,1,0,5,0.5\n20,2,-0.2,5,0.5\n',{pair:[1,2],burnInSweeps:0,sampleEverySweeps:1},q).map(r=>r.x),[10,20]);
 const o={pair:[1,2],burnInSweeps:1,sampleEveryAttempts:6};
 assert.deepEqual(V.parseCSRO(h+'16,1.6,0,5,0.5\n22,2.2,-0.2,5,0.5\n',o,q).map(r=>r.x),[16,22]);
 assert.throws(()=>V.parseCSRO(h+'16,1.6,0,5,0.5\n',o,q),/length/);
 assert.throws(()=>V.parseCSRO(h+'16,1.6,0,5,0.5\n22,2.2,1.2,5,0.5\n',o,q),/physical/);
});
test('advisory cutoff scan uses complete suffixes',()=>{const a=ar(4096,.5);const v=S.suggest(a);assert.ok(v&&v.start>=0&&v.start<=a.length/2);});
test('designer manifest records attempt stride and retains legacy sweep settings',()=>{
 const lib=require('../../src/research-study.js');
 const p={metadata:{geometry:'bulk',parent:'FCC',lattice_parameter:3.5,count:108},design:{structure:{atom_count:108,boundary:['p','p','p']},potential:{manual:{atom_type_mapping:['Ni','Al']}},protocol:[{kind:'canonical_swap',attempts:5000,temperature_K:600,swap_types:[1,2]}]},studySettings:{intent:'csro',replicas:1,seed:42,pair:[1,2],shell:1,burnInSweeps:0,sampleEveryAttempts:3}};
 assert.deepEqual(lib.validate(p),[]);assert.equal(lib.create(p,'test').objective.sampleEveryAttempts,3);
 p.studySettings.sampleEveryAttempts=undefined;p.studySettings.sampleEverySweeps=1;
 assert.equal(lib.create(p,'test').objective.sampleEverySweeps,1);
 p.studySettings.sampleEveryAttempts=0;assert.ok(lib.validate(p).length);
});
test('MD NPT target metadata only certifies fixed logged pressure schedules',()=>{
 const M=require('../../analyze/md-results.js');
 const log=(end)=>'units metal\ntimestep 0.001\nfix x all npt temp 300 300 0.1 x 0 '+end+' 1.0\nrun 10\nStep Temp Atoms PotEng\n0 300 100 -500\n5 301 100 -499\n10 300 100 -500\nLoop time of 1 on 1 procs for 10 steps with 100 atoms\n';
 const s={kind:'dynamics',ensemble:'NPT',dt:1,steps:10};
 assert.equal(M.parse(log(0),s).constantPressure,true);
 assert.equal(M.parse(log(10),s).constantPressure,false);
});
