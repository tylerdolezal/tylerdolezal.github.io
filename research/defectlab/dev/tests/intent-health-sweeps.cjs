const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm'),path=require('node:path'),{execFileSync}=require('node:child_process');
const I=require('../../src/sgc-study.js'),MC=require('../../simulation/mc-controls.js');
require('../../analyze/scientific-history.js');require('../../analyze/custom-results.js');require('../../analyze/replica-results.js');
const S=require('../../analyze/sgc-results.js'),K=require('../../src/knowledge.js'),P=require('../../src/package.js');
const st={n:4000,t:3,counts:{1:1200,2:2600,3:200}},sgc={kind:'hybrid_c_sgc',attempts:120000,temperature_K:600,seed:11,active_types:[1,2],reference_type:2,swap_types:[1,2],swap_move_fraction:.2,delta_mu_eV:{1:0,2:0}};
const bulk={geometry:'bulk',parent:'FCC',lattice_parameter:3.52};
function design(stage){return {structure:{atom_count:4000,atom_style:'atomic',boundary:['p','p','p'],counts:{1:1200,2:2800}},potential:{manual:{atom_type_mapping:['Cu','Ni'],files:['x.eam'],pair_style:'eam/alloy'}},protocol:[{...stage,tokens:[]}]};}
const settings={intent:'diagnostics',seed:46,replicas:3};
function stage(mode,extra={}){return {...sgc,sgcStudy:{...I.defaults(),mode,...extra}};}
test('matrix intent remains distinct from execution mode and legacy record inference',()=>{
 for(const [s,intent,mode] of [[stage('known',{entry:'range',rangeMin:.8,rangeMax:.9,points:3}),'discovery','known'],[stage('probe'),'discovery','known'],[stage('guided'),'targeted_exploration','known'],[stage('calibrate',{values:'30',production:30}),'calibration','calibrate'],[stage('known'),'fixed_mu','known']]){
  const m=I.make(design(s),bulk,settings);assert.equal(m.study_intent,intent);assert.equal(m.mode,mode);assert.ok(m.conditions.every(c=>c.study_intent===intent));
 }
 const legacy={design:{protocol:[{...stage('known',{entry:'range'}),id:1,workflow_preset:{id:'chemical_potential_mapping',phase:'discovery'}}]}};
 assert.equal(S.studyIntent({mode:'known',stage:'001',conditions:[]},{},null,legacy),'discovery');
 assert.equal(S.studyIntent({mode:'known',conditions:[{delta_mu_eV:{1:0,2:.1}},{delta_mu_eV:{1:0,2:.2}}]},{}),'discovery');
 assert.equal(S.studyIntent({mode:'known',conditions:[]},{}),'fixed_mu');
 assert.equal(S.studyIntent({mode:'calibrate',conditions:[]},{study_intent:'discovery'}),'calibration');
});
test('heart follows prior late-window and execution checks, not correlation; calibration still requires confirmation',()=>{
 const d={status:'verified',expected:3,diagnostics:[{pass:true},{pass:true},{pass:true}]};
 assert.equal(S.conditionHealth({...d,correlationPassed:false},'known').color,'#478568');
 assert.deepEqual(S.conditionHealth({...d,correlationPassed:true},'known'),S.conditionHealth({...d,correlationPassed:false},'known'));
 assert.equal(S.conditionHealth({...d,diagnostics:[{pass:false},{pass:true},{pass:true}]},'known').color,'#b58a38');
 assert.equal(S.conditionHealth({...d,healthFailed:true},'known').color,'#b84d48');
 assert.equal(S.conditionHealth({status:'insufficient_sampling',certified:false},'calibrate').healthy,false);
 assert.equal(S.conditionHealth({status:'converged',certified:true,raw:{statistical_policy:'simsforge.sgc-correlated-sampling.v1'}},'calibrate').healthy,true);
});
test('sweep hint counts participating sites and explicitly labels initial-population references',()=>{
 assert.equal(MC.equivalentSweeps(sgc,{n:4000,t:2,counts:{1:1200,2:2800}}),30);
 assert.equal(MC.equivalentSweeps(sgc,st),120000/3800);
 const c={...sgc,kind:'canonical_swap'};
 assert.equal(MC.equivalentSweeps(c,st),120000/3800);
 assert.equal(MC.equivalentSweeps({...sgc,attempts:1},st),1/3800);
 assert.deepEqual(MC.sweepEstimate({...sgc,kind:'hybrid_sgc_gcmc'},st),{value:30,label:'initial atom population'});
 assert.equal(MC.equivalentSweeps({...sgc,sgcStudy:{mode:'calibrate'}},st),null);
 assert.deepEqual(MC.sweepEstimate({...c,site_permissions:{host:[1,2],oct:[3],tet:[]}},st),{value:30,label:'initial atom population'});
 assert.deepEqual(MC.sweepEstimate(sgc,st,{prior:[{kind:'sgc_transmute',active_types:[1,3]}]}),{value:120000/3800,label:'initial participating atom population'});
 assert.equal(MC.equivalentSweeps(sgc,st,{prior:[{kind:'sgc_transmute',active_types:[1,2]}]}),120000/3800);
 assert.deepEqual(MC.sweepEstimate(sgc,st,{reserved:[1]}),{value:30,label:'initial atom population'});
 assert.equal(MC.equivalentSweeps(sgc,{...st,n:4001}),null);
});
test('designer renders only a muted text hint, refreshes on input, and labels unavailable counts',()=>{
 const html=fs.readFileSync(path.resolve(__dirname,'../../simulation/index.html'),'utf8'),nodes=[];
 const node=(tag,text,parent)=>{const e={tag,textContent:text,children:[],dataset:{},style:{}};nodes.push(e);parent.children.push(e);return e;};
 const s={...sgc,kind:'canonical_swap',id:1},fields={children:[]};
 const ctx=vm.createContext({MC,structure:{n:4000,t:2,counts:{1:1200,2:2800}},stages:[s],mcSiteManifest:null,meta:null,node,fields,s,reservedFor:()=>[],renderSitePermissions:()=>{},document:{querySelectorAll:()=>nodes.filter(n=>n.dataset.mcSweeps)}});
 const renderer=html.slice(html.indexOf('function renderMCFields('),html.indexOf('function protocolErrors('));
 const refresh=html.slice(html.indexOf('function updateProtocol(){'),html.indexOf(' SF.refreshOverview?.();',html.indexOf('function updateProtocol(){')))+'}';
 vm.runInContext(renderer+refresh+'renderMCFields(fields,s);updateProtocol();',ctx);
 const input=nodes.find(n=>n.id==='stage-1-attempts'),hint=nodes.find(n=>n.dataset.mcSweeps);
 assert.equal(hint.tag,'small');assert.equal(hint.className,'muted');assert.equal(hint.textContent,'Equivalent MC sweeps: 30');
 assert.equal(fields.children[0].children.at(-1),hint);input.value='80000';input.oninput();assert.equal(hint.textContent,'Equivalent MC sweeps: 20');
 input.value='';input.oninput();assert.equal(hint.hidden,false);assert.equal(hint.textContent,'Equivalent MC sweeps: unavailable');
});
function unpack(buffer){const a=Buffer.from(buffer),files=new Map();let off=0;while(a.readUInt32LE(off)===0x04034b50){const n=a.readUInt16LE(off+26),e=a.readUInt16LE(off+28),size=a.readUInt32LE(off+18),name=a.subarray(off+30,off+30+n).toString(),start=off+30+n+e;files.set(name,a.subarray(start,start+size).toString());off=start+size;}return files;}
test('real package builder preserves intent in both manifests and condition files; runner dispatch unchanged',async()=>{
 const prior=global.SimsForgeMCPython;
 global.SimsForgeMCPython={'engine.py':'fixture','execute_plan.py':'fixture','replica_runner.py':'fixture','condition_runner.py':'fixture'};
 try{
  for(const [s,wanted] of [[stage('known',{entry:'range',rangeMin:.8,rangeMax:.9,points:3}),'discovery'],[stage('calibrate',{values:'30',production:30}),'calibration']]){
   const f=new Blob(['potential']);f.name='x.eam';
   const p={data:new Blob(['structure']),design:design(s),metadata:bulk,studySettings:settings,potentialFiles:[f],compiled:{schema_version:5,files:{'main.in':'# test','postprocess.in':'# test','potential.mod':'# test','initialize.in':'# test','mc_plan.json':JSON.stringify({stages:[{kind:s.kind,checkpoint_end:false,trace_format:'scientific'}]})}}};
   const originalAll=K.all;K.all=async()=>[];
   let z;try{z=await P.build(p,{job_name:'fixture',environment:'local'},'','fixture','export-id','','fixture','');}finally{K.all=originalAll;}
   const files=unpack(await z.arrayBuffer()),read=n=>JSON.parse(files.get('fixture/'+n)),m=read('configuration/sgc-study.json');
   assert.deepEqual(m,read('results/sgc-study.json'));assert.equal(m.study_intent,wanted);assert.equal(read('results/conditions/C001/condition.json').study_intent,wanted);
   if(wanted==='discovery'){assert.equal(read('results/conditions/C001/research-study.json').study_intent,wanted);assert.equal(read('results/conditions/C001/metadata.json').study_intent,wanted);}
   const taskCount=Number(execFileSync('python',['-c','import json,sys;from mc.condition_runner import tasks;print(len(list(tasks(json.load(sys.stdin)))))'],{input:JSON.stringify(m),cwd:path.resolve(__dirname,'../..'),encoding:'utf8'}));
   assert.equal(taskCount,wanted==='discovery'?9:1);
  }
 }finally{global.SimsForgeMCPython=prior;}
});
