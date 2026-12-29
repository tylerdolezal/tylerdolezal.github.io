/* Condition expansion for known and calibrated semi-grand studies. */
(function(root){
'use strict';
const kinds=new Set(['sgc_transmute','hybrid_c_sgc']);
const defaults=()=>({mode:'known',temperatures:'',values:'',entry:'list',rangeMin:-0.5,rangeMax:0.5,points:9,guideLow:5,guideHigh:30,initializeNearTarget:true,burn:10,production:30,iterations:10,tolerance:1,step:0.05,initialMu:'',confirmBulk:false});
const requested=s=>!!s?.sgcStudy&&(s.sgcStudy.mode!=='known'||s.sgcStudy.entry==='range'||!!s.sgcStudy.temperatures?.trim()||!!s.sgcStudy.values?.trim());
const num=(v,label)=>{if(String(v).trim()===''||!Number.isFinite(Number(v)))throw Error('Enter numeric '+label+'.');return Number(v)};
const ints=(v,min,max,label)=>{if(!Number.isSafeInteger(v)||v<min||v>max)throw Error(label+' must be '+min+'–'+max+'.');return v};
function samplingBudget(production,replicas){
 const valid=Number.isSafeInteger(production)&&production>=1&&Number.isSafeInteger(replicas)&&replicas>=2&&replicas<=16;
 if(!valid)return {valid:false,minimumProduction:null};
 const needed=Math.max(2,Math.ceil(12/replicas)),block=Math.max(2,Math.min(8,Math.floor(production/needed))),perReplica=Math.floor(production/block),total=replicas*perReplica;
 return {valid:perReplica>=2&&total>=12,minimumProduction:2*needed,block,perReplica,total};
}
function expand(s){
 if(!requested(s))return null;
 const o={...defaults(),...s.sgcStudy},cal=o.mode==='calibrate',discovery=['probe','guided'].includes(o.mode),ref=s.reference_type,types=s.active_types??[],others=types.filter(t=>t!==ref);
 if(!['known','calibrate','probe','guided'].includes(o.mode)||!types.includes(ref)||!others.length)throw Error('Choose an SGC reference and participating species.');
 const temperatures=o.temperatures.trim()?o.temperatures.split(/[,;\s]+/).map(v=>num(v,'temperature')):[s.temperature_K];
 if(!temperatures.every(t=>Number.isFinite(t)&&t>=0.01&&t<=1e6))throw Error('Temperatures must be 0.01–1,000,000 K.');
 if(new Set(temperatures).size!==temperatures.length)throw Error('Remove duplicate temperatures.');
 if(discovery){
  if(others.length!==1)throw Error('Energy-probe and library-guided discovery currently require exactly two active species. Use prescribed vectors for multicomponent SGC.');
  ints(o.points,2,100,'Chemical-potential points');
  if(temperatures.length*o.points>100)throw Error('Use at most 100 conditions per study.');
  if(o.mode==='guided'&&!(Number.isFinite(o.guideLow)&&Number.isFinite(o.guideHigh)&&o.guideLow>=0&&o.guideHigh<=100&&o.guideLow<o.guideHigh))throw Error('Choose a composition interval from 0 to 100 at.%.');
  return temperatures.flatMap(T=>Array.from({length:o.points},(_,i)=>({temperature_K:T,discovery:{method:o.mode==='probe'?'dilute_energy_probe':'knowledge_library',index:i,points:o.points,reference_type:ref,active_types:types.slice(),...(o.mode==='guided'?{target_fractions:[o.guideLow/100,o.guideHigh/100]}:{})}})));
 }
 let vectors;
 if(!cal&&o.entry==='range'){
  if(others.length!==1)throw Error('An evenly spaced range requires two active species. Use explicit vectors for multicomponent systems.');
  ints(o.points,2,100,'Chemical-potential points');
  if(!(Number.isFinite(o.rangeMin)&&Number.isFinite(o.rangeMax)&&o.rangeMax>o.rangeMin&&Number.isFinite(o.rangeMax-o.rangeMin)))throw Error('Enter a signed Δμ range with the upper bound greater than the lower bound.');
  vectors=Array.from({length:o.points},(_,i)=>({[others[0]]:i===o.points-1?o.rangeMax:o.rangeMin+(o.rangeMax-o.rangeMin)*i/(o.points-1),[ref]:0}));
 }else if(o.values.trim()){
  const rows=others.length===1?o.values.trim().split(/[,;\s]+/).map(v=>[v]):o.values.trim().split(/[;\n]+/).map(row=>row.trim().split(/[,\s]+/));
  vectors=rows.map(row=>{if(row.length!==others.length)throw Error('Each condition must contain '+others.length+' values in species order.');
   const a=row.map(v=>num(v,cal?'target at.%':'chemical potential'));
   const sum=a.reduce((x,y)=>x+y,0);
   if(cal&&(!a.every(v=>v>0&&v<100)||!(sum<100)))throw Error('Targets must be positive and leave a positive reference composition.');
   const result=Object.fromEntries(others.map((t,i)=>[t,cal?a[i]/100:a[i]]));result[ref]=cal?1-sum/100:0;return result});
 }else if(cal)throw Error('Enter at least one target composition in at.%.');
 else vectors=[Object.fromEntries(types.map(t=>[t,s.delta_mu_eV?.[t]]))];
 if(!cal&&vectors.some(v=>!types.every(t=>Number.isFinite(v[t]))||v[ref]!==0||!Number.isFinite(Math.max(...Object.values(v))-Math.min(...Object.values(v)))))throw Error('Enter finite signed Δμ for every participating species.');
 if(new Set(temperatures).size!==temperatures.length||new Set(vectors.map(v=>JSON.stringify(v))).size!==vectors.length)throw Error('Remove duplicate temperatures or chemical-potential/composition conditions.');
 if(temperatures.length*vectors.length>100)throw Error('Use at most 100 conditions per study.');
 if(cal){
  ints(o.burn,0,Number.MAX_SAFE_INTEGER,'Burn-in sweeps');ints(o.production,1,Number.MAX_SAFE_INTEGER,'Production sweeps');
  ints(o.iterations,1,Number.MAX_SAFE_INTEGER,'Maximum iterations');
  if(!(Number.isFinite(o.tolerance)&&o.tolerance>0&&o.tolerance<100))throw Error('Enter a positive composition tolerance below 100 at.%.');
  if(o.initialMu.trim()){const a=o.initialMu.trim().split(/[,;\s]+/);if(a.length!==others.length||!a.every(v=>Number.isFinite(Number(v))))throw Error('Enter one initial Δμ for each nonreference species.');}
  if(!(Number.isFinite(o.step)&&o.step>0))throw Error('Enter a positive maximum Δμ step.');
 }
 return temperatures.flatMap(T=>vectors.map(v=>({temperature_K:T,...(cal?{target_fractions:v}:{delta_mu_eV:v})})));
}
function effective(s){if(!requested(s))return s;try{const first=expand(s)[0];return {...s,temperature_K:first.temperature_K,delta_mu_eV:first.delta_mu_eV??Object.fromEntries(s.active_types.map(t=>[t,0]))};}catch{return ['calibrate','probe','guided'].includes(s.sgcStudy?.mode)?{...s,delta_mu_eV:Object.fromEntries((s.active_types??[]).map(t=>[t,0]))}:s}}
const POLICY='isotropic_zero_pressure_cg.v1';
function eligibleBulk(design,metadata,stage){
 const st=design?.structure, g=metadata?.geometry;
 return design.protocol.length===1&&kinds.has(stage?.kind)&&!stage.pairRole&&
 st?.atom_style==='atomic'&&st?.boundary?.join(' ')==='p p p'&&
 (g==='bulk'||(!g&&stage.sgcStudy?.confirmBulk===true))&&
 !metadata?.defect&&!metadata?.defect_inserted&&!metadata?.frozen_atom_ids?.length&&!metadata?.mechanical?.enabled&&
 !Object.entries(st.counts??{}).some(([t,n])=>n>0&&!stage.active_types?.includes(+t));
}
// Scientific intent is separate from execution mode: prescribed discovery
// and guided exploration both execute fixed chemical potentials.
function intentFor({mode,explicit=[],discoveryMode,discovery,workflow,stage,conditions=[]}={}){
 if(mode==='calibrate')return 'calibration';
 if(mode!=='known')return null;
 const permitted=['discovery','targeted_exploration','fixed_mu'];
 const declared=[...new Set(explicit.filter(v=>permitted.includes(v)))];
 if(declared.length===1)return declared[0];
 if(discoveryMode==='guided'||discovery?.method==='knowledge_library'||workflow?.phase==='targeted'||stage?.sgcStudy?.mode==='guided')return 'targeted_exploration';
 if(discoveryMode==='probe'||discovery?.method==='dilute_energy_probe'||workflow?.phase==='discovery'||stage?.sgcStudy?.mode==='probe'||stage?.sgcStudy?.entry==='range'||stage?.workflow_preset?.id==='chemical_potential_mapping'&&stage.workflow_preset.phase==='discovery')return 'discovery';
 const vectors=new Set(conditions.filter(c=>c.delta_mu_eV).map(c=>JSON.stringify(Object.entries(c.delta_mu_eV).sort(([a],[b])=>a.localeCompare(b)))));
 return vectors.size>1?'discovery':'fixed_mu';
}
const intentLabel=intent=>({discovery:'Δμ discovery',targeted_exploration:'Targeted composition exploration',fixed_mu:'Fixed Δμ sampling',calibration:'Adaptive Δμ calibration'}[intent]??'SGC-MC');
function make(design,metadata,settings){
 const stages=design?.protocol??[],selected=stages.filter(requested);
 if(!selected.length&&settings&&stages.length===1&&eligibleBulk(design,metadata,stages[0]))selected.push(stages[0]);
 if(!selected.length)return null;
 if(selected.length!==1)throw Error('Configure only one SGC condition study per job.');
 const stage=selected[0],index=stages.indexOf(stage),o={...defaults(),...stage.sgcStudy},cal=o.mode==='calibrate',discovery=['probe','guided'].includes(o.mode);
 if(!kinds.has(stage.kind)||stage.pairRole||index!==stages.length-1||!stages.slice(0,index).every(s=>s.kind==='minimization'))throw Error('SGC studies require one final SGC or C+SGC stage, with only optional preceding minimization.');
 const list=expand(stage)??[{temperature_K:stage.temperature_K,delta_mu_eV:stage.delta_mu_eV}];
 const replicas=settings?.replicas;if(!Number.isSafeInteger(replicas)||replicas<1||replicas>20)throw Error('Choose 1–20 independent replicas per condition.');
 if(discovery){
  if(design.structure?.atom_style!=='atomic')throw Error('Discovery requires atomic bulk.');
  if(index!==0)throw Error('Discovery automatically relaxes the initial bulk geometry; remove preceding stages.');
  const g=metadata?.geometry;
  if((g&&g!=='bulk')||metadata?.defect_inserted||metadata?.defect||metadata?.frozen_atom_ids?.length||metadata?.mechanical?.enabled||(!g&&!o.confirmBulk))throw Error('Energy-probe and library-guided discovery require a defect-free bulk configuration. Confirm manual bulk if needed.');
  if(design.structure?.boundary?.join(' ')!=='p p p')throw Error('Discovery requires three periodic boundaries.');
  if(Object.entries(design.structure?.counts??{}).some(([t,n])=>n>0&&!stage.active_types.includes(+t)))throw Error('Discovery requires all occupied species in the substitutional pool.');
 }
 if(cal){
  if(design.structure?.atom_style!=='atomic')throw Error('Calibration requires atomic bulk.');
  if(index!==0)throw Error('Calibration automatically performs one shared zero-pressure isotropic CG relaxation; remove preceding stages.');
  const g=metadata?.geometry;
  if((g&&g!=='bulk')||metadata?.defect_inserted||metadata?.defect||metadata?.frozen_atom_ids?.length||metadata?.mechanical?.enabled||(!g&&!o.confirmBulk))throw Error('Calibration requires a defect-free bulk configuration. Confirm manual bulk if needed.');
  if(design.structure?.boundary?.join(' ')!=='p p p')throw Error('Calibration requires three periodic boundaries.');
  if(Object.entries(design.structure?.counts??{}).some(([t,n])=>n>0&&!stage.active_types.includes(+t)))throw Error('Calibration requires all occupied species in the substitutional pool.');
  if(!Number.isInteger(replicas)||replicas<2||replicas>16)throw Error('Calibration requires 2–16 independent sampling replicas per condition.');
  const budget=samplingBudget(o.production,replicas);
  if(!budget.valid)throw Error('Calibration sampling insufficient: '+budget.total+' complete blocks; need 12 total and 2 per replica. Use at least '+budget.minimumProduction+' production sweeps with '+replicas+' replicas (30 recommended initially).');
 }
 const mode=cal?'calibrate':'known',stageId=String(index+1).padStart(3,'0'),study_intent=intentFor({mode,stage,conditions:list});
 return {schema:'simsforge.sgc-study.v1',mode,study_intent,stageId,replicas,...(eligibleBulk(design,metadata,stage)?{initial_relaxation_policy:POLICY}:{}),...(discovery?{discovery_mode:o.mode}:{}),...(o.mode==='guided'&&o.initializeNearTarget!==false?{composition_initialization:'target_offset_v1'}:{}),conditions:list.map((v,i)=>{
  const condition={id:'C'+String(i+1).padStart(3,'0'),study_intent,...v};
  if(discovery)condition.discovery.confirm_manual_bulk=!!o.confirmBulk;
  if(cal)condition.calibration={schema:'simsforge.sgc-calibration-input.v1',ensemble:'fixed_volume',confirm_manual_bulk:!!o.confirmBulk,
   temperature_K:v.temperature_K,target_fractions:v.target_fractions,active_types:stage.active_types,reference_type:stage.reference_type,
   initial_guess_mode:o.initialMu.trim()?'manual':'auto',initial_delta_mu_eV:Object.fromEntries(stage.active_types.map(t=>[t,t===stage.reference_type||!o.initialMu.trim()?0:Number(o.initialMu.trim().split(/[,;\s]+/)[stage.active_types.filter(x=>x!==stage.reference_type).indexOf(t)])])),composition_tolerance:o.tolerance/100,max_iterations:o.iterations,max_step_eV:o.step,
   watchdog:true,sampling:{replicas,burn_sweeps:o.burn,production_sweeps:o.production,sample_every_sweeps:1,seed:1},
   ...(stage.kind==='hybrid_c_sgc'?{swap_types:stage.swap_types,swap_move_fraction:stage.swap_move_fraction}:{})};
  return condition;
 })};
}
function resolveGuided(matrix,records,identity,knowledge){
 if(matrix?.discovery_mode!=='guided')return matrix;
 if(matrix.initial_relaxation_policy)identity={...identity,initial_relaxation_policy:matrix.initial_relaxation_policy};
 const plans=new Map();
 for(const c of matrix.conditions){
  const d=c.discovery,T=c.temperature_K,key=String(T);
  if(!plans.has(key))plans.set(key,knowledge.guideRange(records,identity,{...d,temperature_K:T},...d.target_fractions));
  const plan=plans.get(key),solute=d.active_types.find(t=>t!==d.reference_type);
  const [low,high]=d.target_fractions,target=d.index===d.points-1?high:low+(high-low)*d.index/(d.points-1);
  const prediction=knowledge.predict(plan.curve,target),{curve,...provenance}=plan;
  c.delta_mu_eV={[d.reference_type]:0,[solute]:prediction.delta_mu_eV};
  c.discovery={...d,...provenance,target_fraction:target,prediction,confidence_level:Math.min(plan.confidence_level,prediction.confidence_level)};
  if(matrix.composition_initialization==='target_offset_v1'){
   const count=matrix.replicas,offset=0.02;
   c.initialization={policy:'target_offset_v1',solute_type:solute,reference_type:d.reference_type,target_fraction:target,offset_fraction:offset,
    replicas:Array.from({length:count},(_,i)=>({id:'R'+String(i+1).padStart(2,'0'),fraction:Math.max(0,Math.min(1,target+(count===1?0:offset*(2*i/(count-1)-1))))}))};
  }
 
 }
 for(const T of plans.keys()){
  const values=matrix.conditions.filter(c=>String(c.temperature_K)===T).map(c=>c.delta_mu_eV[c.discovery.active_types.find(t=>t!==c.discovery.reference_type)]);
  if(values.some((v,i)=>i&&v<=values[i-1]))throw Error('Predicted Δμ conditions are not distinct and increasing; resolve the composition interval with a prescribed sweep.');
 }
 return matrix;
}
function taskCount(matrix){return matrix.conditions.length*(matrix.mode==='calibrate'?1:matrix.replicas)}
root.SFSGCStudy={defaults,requested,expand,effective,make,taskCount,resolveGuided,samplingBudget,intentFor,intentLabel};if(typeof module!=='undefined')module.exports=root.SFSGCStudy;
})(globalThis);

