/* Condition expansion for known and calibrated semi-grand studies. */
(function(root){
'use strict';
const kinds=new Set(['sgc_transmute','hybrid_c_sgc']);
const defaults=()=>({mode:'known',temperatures:'',values:'',burn:24,production:120,iterations:12,tolerance:1,step:0.05,initialMu:'',confirmBulk:false});
const requested=s=>!!s?.sgcStudy&&(s.sgcStudy.mode==='calibrate'||!!s.sgcStudy.temperatures?.trim()||!!s.sgcStudy.values?.trim());
const num=(v,label)=>{if(String(v).trim()===''||!Number.isFinite(Number(v)))throw Error('Enter numeric '+label+'.');return Number(v)};
const ints=(v,min,max,label)=>{if(!Number.isSafeInteger(v)||v<min||v>max)throw Error(label+' must be '+min+'–'+max+'.');return v};
function expand(s){
 if(!requested(s))return null;
 const o={...defaults(),...s.sgcStudy},cal=o.mode==='calibrate',ref=s.reference_type,types=s.active_types??[],others=types.filter(t=>t!==ref);
 if(!['known','calibrate'].includes(o.mode)||!types.includes(ref)||!others.length)throw Error('Choose an SGC reference and participating species.');
 const temperatures=o.temperatures.trim()?o.temperatures.split(/[,;\s]+/).map(v=>num(v,'temperature')):[s.temperature_K];
 if(!temperatures.every(t=>Number.isFinite(t)&&t>=0.01&&t<=1e6))throw Error('Temperatures must be 0.01–1,000,000 K.');
 let vectors;
 if(o.values.trim()){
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
  ints(o.burn,1,1000000,'Burn-in sweeps');ints(o.production,48,1000000,'Production sweeps');
  ints(o.iterations,2,1000,'Maximum iterations');
  if(!(Number.isFinite(o.tolerance)&&o.tolerance>0&&o.tolerance<100))throw Error('Enter a positive composition tolerance below 100 at.%.');
  if(o.initialMu.trim()){const a=o.initialMu.trim().split(/[,;\s]+/);if(a.length!==others.length||!a.every(v=>Number.isFinite(Number(v))))throw Error('Enter one initial Δμ for each nonreference species.');}
  if(!(Number.isFinite(o.step)&&o.step>0))throw Error('Enter a positive maximum Δμ step.');
 }
 return temperatures.flatMap(T=>vectors.map(v=>({temperature_K:T,...(cal?{target_fractions:v}:{delta_mu_eV:v})})));
}
function effective(s){if(!requested(s))return s;try{const first=expand(s)[0];return {...s,temperature_K:first.temperature_K,delta_mu_eV:first.delta_mu_eV??Object.fromEntries(s.active_types.map(t=>[t,0]))};}catch{return s.sgcStudy?.mode==='calibrate'?{...s,delta_mu_eV:Object.fromEntries((s.active_types??[]).map(t=>[t,0]))}:s}}
function make(design,metadata,settings){
 const stages=design?.protocol??[],selected=stages.filter(requested);
 if(!selected.length)return null;
 if(selected.length!==1)throw Error('Configure only one SGC condition study per job.');
 const stage=selected[0],index=stages.indexOf(stage),o={...defaults(),...stage.sgcStudy},cal=o.mode==='calibrate';
 if(!kinds.has(stage.kind)||stage.pairRole||index!==stages.length-1||!stages.slice(0,index).every(s=>s.kind==='minimization'))throw Error('SGC studies require one final SGC or C+SGC stage, with only optional preceding minimization.');
 const list=expand(stage);
 const replicas=settings?.replicas;if(!Number.isSafeInteger(replicas)||replicas<1||replicas>20)throw Error('Choose 1–20 independent replicas per condition.');
 if(cal){
  if(index!==0)throw Error('Calibration automatically performs one initial fixed-volume CG relaxation; remove preceding stages.');
  const g=metadata?.geometry;
  if((g&&g!=='bulk')||metadata?.defect_inserted||metadata?.defect||metadata?.frozen_atom_ids?.length||metadata?.mechanical?.enabled||(!g&&!o.confirmBulk))throw Error('Calibration requires a defect-free bulk configuration. Confirm manual bulk if needed.');
  if(design.structure?.boundary?.join(' ')!=='p p p')throw Error('Calibration requires three periodic boundaries.');
  if(Object.entries(design.structure?.counts??{}).some(([t,n])=>n>0&&!stage.active_types.includes(+t)))throw Error('Calibration requires all occupied species in the substitutional pool.');
  if(!Number.isInteger(replicas)||replicas<2||replicas>16)throw Error('Calibration requires 2–16 independent sampling replicas per condition.');
 }
 const mode=cal?'calibrate':'known',stageId=String(index+1).padStart(3,'0');
 return {schema:'simsforge.sgc-study.v1',mode,stageId,replicas,conditions:list.map((v,i)=>{
  const condition={id:'C'+String(i+1).padStart(3,'0'),...v};
  if(cal)condition.calibration={schema:'simsforge.sgc-calibration-input.v1',ensemble:'fixed_volume',confirm_manual_bulk:!!o.confirmBulk,
   temperature_K:v.temperature_K,target_fractions:v.target_fractions,active_types:stage.active_types,reference_type:stage.reference_type,
   initial_guess_mode:o.initialMu.trim()?'manual':'auto',initial_delta_mu_eV:Object.fromEntries(stage.active_types.map(t=>[t,t===stage.reference_type||!o.initialMu.trim()?0:Number(o.initialMu.trim().split(/[,;\s]+/)[stage.active_types.filter(x=>x!==stage.reference_type).indexOf(t)])])),composition_tolerance:o.tolerance/100,max_iterations:o.iterations,max_step_eV:o.step,
   sampling:{replicas,burn_sweeps:o.burn,production_sweeps:o.production,sample_every_sweeps:1,seed:1},
   ...(stage.kind==='hybrid_c_sgc'?{swap_types:stage.swap_types,swap_move_fraction:stage.swap_move_fraction}:{})};
  return condition;
 })};
}
function taskCount(matrix){return matrix.conditions.length*(matrix.mode==='calibrate'?1:matrix.replicas)}
root.SFSGCStudy={defaults,requested,expand,effective,make,taskCount};if(typeof module!=='undefined')module.exports=root.SFSGCStudy;
})(globalThis);
