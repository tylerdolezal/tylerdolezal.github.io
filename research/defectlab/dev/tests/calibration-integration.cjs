const assert=require('node:assert/strict'),{test}=require('node:test'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),{execFileSync}=require('node:child_process');
const dir=path.resolve(__dirname,'../..');process.chdir(dir);
require('../../analyze/scientific-history.js');require('../../analyze/custom-results.js');require('../../analyze/replica-results.js');const S=require('../../analyze/sgc-results.js'),K=require('../../src/knowledge.js');
function report(){
 return JSON.parse(execFileSync('python',['-c',`import json, numpy as np
from mc.test_calibration import defaults,oracle
from mc.calibration import calibrate
c=defaults(active_types=[1,2]);sam=oracle(c)
def provider(mu,i):
 return dict(samples=sam(mu,i),replica_seeds=[100*i+j for j in range(4)],sample_every_attempts=10,sampling_folder=f'iteration-{i:03d}')
r=calibrate(c,provider);r.update(calibration_type='fixed_volume_frozen_bulk_SGC');print(json.dumps(r,allow_nan=False))
`],{encoding:'utf8'}));
}
test('Python reports import in browser parser; corrupt evidence fails and legacy watchdog imports',()=>{
 const r=report();assert.equal(r.status,'converged');
 const parsed=global.SFCustomResults.calibration(r);assert.equal(parsed.correlated,true);assert.equal(parsed.status,'converged');
 const bad=structuredClone(r);bad.records.at(-1).sampling_diagnostics['1'].chains[0].ess=1;
 assert.throws(()=>global.SFCustomResults.calibration(bad),/diagnostic|evidence|sampling/);
 const legacy=structuredClone(r);delete legacy.statistical_policy;legacy.status='budget_exhausted';legacy.best_candidate=null;legacy.delta_mu_eV=null;legacy.records=[{iteration:1,status:'watchdog_rejected',delta_mu_eV:{1:0,2:0}}];legacy.iterations=1;
 assert.equal(global.SFCustomResults.calibration(legacy).records[0].status,'watchdog_rejected');
});
function worker(data){
 let result;const ctx=vm.createContext({postMessage:x=>result=x,importScripts:()=>vm.runInContext(fs.readFileSync('analyze/statistics.js','utf8'),ctx)});
 vm.runInContext(fs.readFileSync('analyze/statistics-worker.js','utf8'),ctx);ctx.onmessage({data});return result;
}
function model(){const h='a'.repeat(64);return {family:'LAMMPS',pair_style:'eam/alloy',files:['x.eam'],atom_type_mapping:['Ni','Cu'],fingerprints:{'configuration/structure.data':h,'sims_file/potential.mod':h,'sims_file/initialize.in':h,'potentials/x.eam':h}}}
function knownEvidence(){
 let seed=20;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
 const chains=Array.from({length:4},(_,i)=>{const a=Float64Array.from({length:1500},()=>.4+(rnd()-.5)*.1);return {id:'R'+i,seed:i+1,arrays:[a,a.map(x=>1-x)]};});
 const e=worker({sgc:{chains,types:[1,2],temperature:600,activeCount:100,reference:1}});
 assert.equal(e.reliable,true);assert.ok(e.susceptibility_fraction_per_eV.matrix[0][0]>0);
 const mean=Object.fromEntries([1,2].map(t=>[t,e.diagnostics[t].chains.reduce((a,c)=>a+c.mean,0)/4]));
 return {e,mean,chains};
}
test('worker to Knowledge Library: screened vs legacy, MCSE spread, no duplicate record',async()=>{
 const {e,mean}=knownEvidence(),m=model(),sys={typeMap:{1:'Ni',2:'Cu'},geometry:'bulk',boundary:['p','p','p'],atomCount:100,parent:'FCC'};
 const base={quality:'stationarity_screen_pass',model:m,system:sys,observations:{temperature_K:600,reference_type:1,delta_mu_eV:{1:0,2:.1},active_types:[1,2],active_atom_count:100,atom_count:100,replicas:4,expected:4,source:{seeds:[1,2,3,4]},diagnostics:[0,1,2,3].map(i=>({id:'R'+i,pass:true})),late_composition_at_percent:Object.fromEntries([1,2].map(t=>[t,{mean:100*mean[t],n:4,sd:.1}]))}};
 const legacy=await K.record('sgc_known',base),fresh=await K.record('sgc_known',{...base,observations:{...base.observations,correlated_sampling:e}});
 assert.equal(K.confidence(legacy).level,1);assert.equal(K.confidence(fresh).level,2);
 const cond={temperature_K:600,reference_type:1,active_types:[1,2]};
 const candidates=K.candidates([legacy,fresh],m,cond);
 assert.equal(candidates.length,1);assert.equal(candidates[0].record.id,fresh.id);
 const tagged=await K.record('sgc_known',{...base,observations:{...base.observations,correlated_sampling:e,study_intent:'discovery'}});
 const updated=K.candidates([legacy,fresh,tagged],m,cond);
 assert.equal(updated.length,1);assert.equal(updated[0].record.id,tagged.id);
 assert.equal(K.displayIsotherm(K.isothermGroups([fresh,tagged])[0]).raw.length,1);
 const group=K.isothermGroups([legacy,fresh])[0],curve=K.displayIsotherm(group);
 assert.equal(curve.raw.length,1);assert.equal(curve.raw[0].spread_kind,'correlated_mcse');
});
test('calibration record confirmed only with new provenance',async()=>{
 const r=report(),m=model();Object.assign(r,{energy_model:m,input_sha256:m.fingerprints,element_by_type:{1:'Ni',2:'Cu'},configuration:{geometry:'bulk',parent:'FCC'},cell:{pbc:[true,true,true]},initial_relaxation:{status:'converged'}});
 const result=global.SFCustomResults.calibration(r);
 const fresh=await K.calibration({certified:true,raw:r,result});
 assert.equal(K.confidence(fresh).level,3);assert.equal(fresh.observations.study_intent,'calibration');
 const legacy=await K.calibration({certified:true,raw:r,result:{correlated:false}});
 assert.equal(K.confidence(legacy).level,1);
});
test('existing scientific-history folder imports and feeds a correlated condition record',async()=>{
 const n=24000,N=40,files=[],m=model(),system={typeMap:{1:'Ni',2:'Cu'},atomCount:N,geometry:'bulk',parent:'FCC',boundary:['p','p','p']};
 const study={schema:'simsforge.research-study.v1',exportId:'fixture',protocol:[{id:'001',kind:'sgc_transmute',attempts:n,temperatureK:600,deltaMuEV:{1:0,2:0}}],system,energy_model:m,replicas:[{id:'R01',seed:1},{id:'R02',seed:2},{id:'R03',seed:3},{id:'R04',seed:4}]};
 const file=(p,t)=>({name:p.split('/').at(-1),webkitRelativePath:p,size:Buffer.byteLength(t),text:async()=>t});
 files.push(file('results/research-study.json',JSON.stringify(study)));
 for(const r of study.replicas){
  let seed=r.seed,k=N/2;const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;};
  const rows=['attempt,decision,state_E_eV,old_type,proposed_type'];let accepted=0;
  for(let i=1;i<=n;i++){
   const old=random()<k/N?2:1,proposed=3-old,ok=random()<.75;
   if(ok){k+=old===1?1:-1;accepted++;}
   rows.push([i,ok?'accepted':'rejected',ok?-100:'',old,proposed].join(','));
  }
  const summary={schema:'simsforge.mc-stage-summary.v1',history_schema:'simsforge.mc-state-history.v1',move_trace:'history.csv.gz',kind:'sgc_transmute',id:'001',attempts:n,seed:r.seed,temperature_K:600,initial_energy_eV:-100,final_energy_eV:-100,atom_count:N,active_atom_count:N,spectator_atom_count:0,active_types:[1,2],reference_type:1,delta_mu_eV:{1:0,2:0},type_populations_initial:{1:N/2,2:N/2},type_populations_final:{1:N-k,2:k},accepted_transmutations:accepted,rejected_transmutations:n-accepted};
  const prefix='results/replicas/'+r.id+'/mc_001/';
  files.push(file(prefix+'summary.json',JSON.stringify(summary)),file(prefix+'history.csv',rows.join('\n')));
 }
 const found=await S.discover(files);assert.equal(found.sets.length,1);
 const d=await S.read(found.sets[0],found.sets[0].conditions[0]);assert.equal(d.valid.length,4,d.rows?.map(r=>r.note).join('; '));
 // Worker bridge runs the exact worker script, not a replacement estimator.
 global.Worker=class{postMessage(data){queueMicrotask(()=>this.onmessage({data:worker(data)}));}terminate(){}};
 d.correlatedEvidence=await S.correlatedSummary(d);assert.equal(d.correlatedEvidence.schema,'simsforge.sgc-correlated-sampling.v1');
 assert.ok(d.correlatedEvidence.diagnostics[1].min_ess>0);
 const rec=await K.known(d,S.summarize(d));assert.equal(rec.observations.study_intent,'fixed_mu');assert.ok(rec.observations.correlated_sampling);assert.equal(rec.observations.replicas,4);
 delete global.Worker;
});
