/* Static template compiler. No simulation is executed in the browser. */
(function(root){
'use strict';
function requireThat(ok,msg){if(!ok)throw Error(msg)}
function substitute(text,values){const result=text.replace(/\{\{([A-Z0-9_]+)\}\}/g,(_,k)=>{requireThat(Object.hasOwn(values,k),'Missing template value '+k);return String(values[k])});requireThat(!/\{\{|\}\}/.test(result),'Unresolved template marker');return result;}
const numeric=(v,label,min=0,integer=false)=>{requireThat(typeof v==='number'&&Number.isFinite(v)&&v>=min&&(!integer||Number.isSafeInteger(v)), 'Invalid '+label);return v};
async function compile(p,load){const d=p?.design;requireThat(d&&p.data,'No completed simulation design.');const files={};const render=async(name,values)=>substitute(await load(name+'_template.in'),values);const b=d.structure.boundary;requireThat(Array.isArray(b)&&b.length===3&&b.every(x=>['p','f','s','m'].includes(x)),'Unsupported boundary conditions');requireThat(d.structure.atom_style==='atomic','Only atomic atom style is supported');files['initialize.in']=await render('initialize',{BOUNDARY:b.join(' ')});
const m=d.potential.manual, names=m.files, actual=p.potentialFiles||[];requireThat(Array.isArray(names)&&names.length&&new Set(names).size===names.length&&names.every(n=>/^[A-Za-z0-9_.+-]+$/.test(n)&&!['.','..'].includes(n)&&actual.some(f=>f.name===n&&f.size>0))&&actual.length===names.length,'Missing or unsafe potential files');requireThat(['eam','eam/alloy','eam/fs','adp','meam'].includes(m.pair_style),'Unsupported pair style');const lines=d.potential.commands?.trim().split(/\r?\n/)||[];requireThat(lines[0]==='pair_style '+m.pair_style&&lines.length>1,'Invalid potential commands');const used=new Set();files['potential.mod']=lines.map((line,i)=>{if(!i)return line;const tokens=line.trim().split(/\s+/);requireThat(tokens[0]==='pair_coeff'&&tokens.every(t=>/^[A-Za-z0-9_.*+-]+$/.test(t)),'Invalid pair coefficient command');return tokens.map(t=>{if(names.includes(t)){used.add(t);return 'potentials/'+t}return t}).join(' ')}).join('\n')+'\n';requireThat(names.every(n=>used.has(n)),'Unused potential file');
requireThat(Array.isArray(d.protocol)&&d.protocol.length,'Empty protocol');let initialized=false;const dataText=await p.data.text();const fixed=p.metadata?.frozen_atom_ids??[];requireThat(Array.isArray(fixed),'Invalid frozen atom IDs');requireThat(!(fixed.length&&p.metadata?.mechanical?.enabled),'Frozen end caps cannot be combined with automatic shear grips');if(fixed.length){const count=Number(dataText.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]);requireThat(Number.isSafeInteger(count)&&fixed.length<count&&new Set(fixed).size===fixed.length&&fixed.every(x=>Number.isSafeInteger(x)&&x>0&&x<=count),'Invalid frozen atom IDs');requireThat(b[2]!=='p','Frozen slab requires nonperiodic z');const ids=[...fixed].sort((a,b)=>a-b),ranges=[];for(let i=0;i<ids.length;){let j=i;while(j+1<ids.length&&ids[j+1]===ids[j]+1)j++;ranges.push(i===j?String(ids[i]):ids[i]+':'+ids[j]);i=j+1;}files['initialize.in']+='\ngroup dl_frozen empty\n';for(let i=0;i<ranges.length;i+=100)files['initialize.in']+='group dl_frozen id '+ranges.slice(i,i+100).join(' ')+'\n';files['initialize.in']+='group dl_mobile subtract all dl_frozen\nvelocity dl_frozen set 0 0 0\nfix dl_hold dl_frozen setforce 0 0 0\ncompute dl_mobile_temp dl_mobile temp\nthermo_modify temp dl_mobile_temp\n';}const hasVelocities=/^\s*Velocities\s*(?:#.*)?$/m.test(dataText);const includes=[];
const mechanical=p.metadata?.mechanical;
if(mechanical?.enabled){
 const count=Number(dataText.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]);
 requireThat(mechanical.schema_version===1&&mechanical.mode==='boundary_driven_shear','Unsupported mechanical boundary metadata');
 requireThat(b.join(' ')==='f f p','Automatic shear grips require f f p boundaries from Defect Geometry');
 requireThat(!fixed.length&&!mechanical.frozen_end_caps,'Frozen end caps cannot be combined with automatic shear grips');
 requireThat(Number.isSafeInteger(count)&&p.metadata.count===count&&count===d.structure.atom_count,'Mechanical metadata atom count does not match the configuration');
 const lower=mechanical.lower_atom_ids,upper=mechanical.upper_atom_ids;
 requireThat(Array.isArray(lower)&&Array.isArray(upper)&&lower.length&&upper.length,'Empty or invalid loading grip');
 const ids=[...lower,...upper],unique=new Set(ids);
 requireThat(ids.length<count&&unique.size===ids.length&&ids.every(id=>Number.isSafeInteger(id)&&id>0&&id<=count),'Invalid or overlapping loading-grip atom IDs');
 requireThat(mechanical.lower_atom_count===lower.length&&mechanical.upper_atom_count===upper.length&&mechanical.mobile_atom_count===count-ids.length,'Mechanical group counts do not match their IDs');
 requireThat(['xy','yz'].includes(mechanical.shear_component)&&[-1,1].includes(mechanical.shear_sign_for_positive_x),'Invalid signed loading geometry');
 const lines=['# Prepared material groups. No forces, displacement or frozen constraints are applied.'];
 function group(name,values){
  const sorted=values.slice().sort((a,b)=>a-b),ranges=[];
  for(let i=0;i<sorted.length;){let j=i;while(j+1<sorted.length&&sorted[j+1]===sorted[j]+1)j++;ranges.push(i===j?String(sorted[i]):sorted[i]+':'+sorted[j]);i=j+1;}
  lines.push('group '+name+' empty');for(let i=0;i<ranges.length;i+=100)lines.push('group '+name+' id '+ranges.slice(i,i+100).join(' '));
 }
 group('dl_lower',lower);group('dl_upper',upper);
 lines.push('group dl_grips union dl_lower dl_upper','group dl_mobile subtract all dl_grips');
 files['mechanical_groups.in']=lines.join('\n')+'\n';
 includes.push('include sims_file/mechanical_groups.in');
}
for(const [i,s] of d.protocol.entries()){const id=String(i+1).padStart(3,'0');const label='Stage '+(i+1)+': ';let kind,values={STAGE_ID:id};if(s.kind==='minimization'){kind='minimize';requireThat(['cg','fire','sd'].includes(s.algorithm),label+'unsupported minimizer');Object.assign(values,{ALGORITHM:s.algorithm,ETOL:numeric(s.etol,label+'energy tolerance'),FTOL:numeric(s.ftol,label+'force tolerance'),ITERATIONS:numeric(s.iterations,label+'iterations',1,true),EVALUATIONS:numeric(s.evaluations,label+'evaluations',1,true)});}else{requireThat(['equilibration','annealing','relaxation','dynamics'].includes(s.kind),label+'mechanical loading is not implemented; remove this stage for compiler testing');requireThat(['NVE','NVT','NPT'].includes(s.ensemble),label+'unsupported ensemble');kind=s.ensemble.toLowerCase();requireThat(kind!=='npt'||(!fixed.length&&b.every(x=>x==='p')),label+'isotropic NPT requires three periodic axes');requireThat(s.kind!=='annealing'||kind!=='nve',label+'annealing requires a thermostat');const dt=numeric(s.dt,label+'timestep',Number.MIN_VALUE)/1000;const steps=Math.round(numeric(s.duration,label+'duration',Number.MIN_VALUE)/dt);numeric(steps,label+'steps',1,true);let init='';if(!initialized){if(!hasVelocities){const temp=numeric(s.temp,label+'initial velocity temperature',Number.MIN_VALUE);init=`velocity ${fixed.length?'dl_mobile':'all'} create ${temp} 4928459 mom yes rot no dist gaussian`;}initialized=true;}Object.assign(values,{DT:dt,STEPS:steps,VELOCITY_INIT:init});if(kind!=='nve')Object.assign(values,{T0:numeric(s.temp,label+'temperature',Number.MIN_VALUE),T1:numeric(s.kind==='annealing'?s.endTemp:s.temp,label+'final temperature',Number.MIN_VALUE),DAMP:numeric(s.damping,label+'damping',Number.MIN_VALUE)});if(kind==='npt'){requireThat(typeof s.pressure==='number'&&Number.isFinite(s.pressure),label+'invalid pressure');Object.assign(values,{PRESSURE:s.pressure,PDAMP:numeric(s.pdamp,label+'barostat damping',Number.MIN_VALUE)});}}const prefix={minimization:'minimize',equilibration:'equilibrate',annealing:'anneal',relaxation:'relax'}[s.kind]||kind;
const stem=prefix+'_'+id;
const tokens=s.tokens??[{kind:'log',frequency:s.logEvery??100},...(s.trajectoryEvery?[{kind:'traj',frequency:s.trajectoryEvery}]:[]),{kind:'data',frequency:'End'}];
requireThat(Array.isArray(tokens)&&new Set(tokens.map(t=>t.kind)).size===tokens.length,label+'duplicate or invalid data tools');
const before=[],during=[],after=[],cleanup=[];let logging=false;
for(const t of tokens){const f=t.frequency;const v={STEM:stem,FREQUENCY:f};switch(t.kind){
case 'log':numeric(f,label+'log interval',1,true);before.push(await render('output/log',v));logging=true;break;
case 'traj':numeric(f,label+'trajectory interval',1,true);during.push(await render('output/trajectory',v));cleanup.push('undump dl_traj');break;
case 'data':requireThat(['Start','End','Both'].includes(f),label+'invalid structure timing');if(f!=='End')before.push(await render('output/structure',{STEM:stem+'_start'}));if(f!=='Start')after.push(await render('output/structure',{STEM:stem}));break;
case 'atom':requireThat(f==='End'||Number.isSafeInteger(f)&&f>0,label+'invalid atomic interval');if(f==='End'){after.push(await render('output/atomic',{STEM:stem,FREQUENCY:1}), 'run 0',await render('output/atomic_cleanup',{}));}else{during.push(await render('output/atomic',v));cleanup.push(await render('output/atomic_cleanup',{}));}break;
case 'rst':if(f==='End')after.push(await render('output/checkpoint_end',v));else{numeric(f,label+'restart interval',1,true);requireThat(s.kind!=='minimization',label+'minimization requires end checkpoint');during.push(await render('output/checkpoint',v));cleanup.push('restart 0');}break;
default:throw Error(label+'unknown data tool');}}
if(!logging)before.unshift('log results/diagnostic.log append','thermo 0');
Object.assign(values,{STAGE_NAME:stem,OUTPUT_BEFORE:before.join('\n'),DUMP_START:during.join('\n'),DUMP_END:cleanup.join('\n'),OUTPUT_AFTER:after.join('\n')});
const filename=id+'_'+kind+'.in';files[filename]=await render(kind,values);if(fixed.length&&kind!=='minimize')files[filename]=files[filename].replace(/(fix stage_\d+) all /,'$1 dl_mobile');includes.push('include sims_file/'+filename);}
files['postprocess.in']=await render('postprocess',{});files['main.in']=await render('main',{STAGE_INCLUDES:includes.join('\n')});return files;}
root.DLCompiler={compile,substitute};if(typeof module!=='undefined')module.exports=root.DLCompiler;
})(globalThis);
