/* Metadata-directed native LAMMPS MD histories (metal units). */
(function(root){
'use strict';
const path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const kinds=new Set(['equilibration','dynamics','annealing','relaxation','loading']);
const prefixes={equilibration:'equilibrate',annealing:'anneal',relaxation:'relax'};
const stem=(s,i)=>(prefixes[s.kind]||(s.kind==='loading'?'mechanical_'+s.mode:String(s.ensemble).toLowerCase()))+'_'+String(i+1).padStart(3,'0');
const finite=Number.isFinite, number=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i;
const fields={Temp:['temperature','Temperature (K)'],PotEng:['pe','Potential energy (eV/atom)'],KinEng:['ke','Kinetic energy (eV/atom)'],TotEng:['total','Total energy (eV/atom)'],Press:['pressure','Pressure (GPa)'],Pxx:['sxx','σxx (GPa)'],Pyy:['syy','σyy (GPa)'],Pzz:['szz','σzz (GPa)'],Pxy:['sxy','σxy (GPa)'],Pxz:['sxz','σxz (GPa)'],Pyz:['syz','σyz (GPa)'],Volume:['volume','Volume (Å³)'],Lx:['lx','Lx (Å)'],Ly:['ly','Ly (Å)'],Lz:['lz','Lz (Å)']};
function parse(text,stage){
 const expected=Number(stage.steps??Math.round(stage.duration*1000/stage.dt));
 let dt=Number(stage.dt)/1000, target=null, constantPressure=false, cols=null, rows=[], run=null, footer=null, warning=[], tableCount=0, secs=null,ranks=null,performance=null,dangerous=null, units='metal';
 for(const raw of text.split(/\r?\n/)){
  const l=raw.trim(); if(!l)continue;
  let m;
  if((m=l.match(/^units\s+(\S+)/)))units=m[1];
  if((m=l.match(/^timestep\s+(\S+)/))&&!rows.length){const t=Number(m[1]);if(finite(t)&&t>0)dt=t;}
  if((m=l.match(/^fix\s+\S+\s+\S+\s+(?:nvt|npt|langevin)\s+(?:temp\s+)?(\S+)\s+(\S+)\s+/i))&&!rows.length){const t=[Number(m[1]),Number(m[2])];if(t.every(v=>finite(v)&&v>0))target=t;}
  if(!rows.length&&/^fix\s+\S+\s+\S+\s+npt\s+/.test(l)){
   const words=l.split(/\s+/),controls=[];
   for(let i=4;i<words.length;i++)if(['iso','aniso','tri','x','y','z','xy','xz','yz'].includes(words[i]))controls.push([Number(words[i+1]),Number(words[i+2])]);
   constantPressure=controls.length>0&&controls.every(([a,b])=>finite(a)&&finite(b)&&a===b);
  }
  if((m=l.match(/^run\s+(\d+)(?:\s|$)/))) {run=Number(m[1]);cols=null;continue;}
  if(/^ERROR\b|^WARNING:.*Lost atoms/i.test(l))warning.push(l);
  if((m=l.match(/^Loop time of (\S+) on (\d+) procs? for (\d+) steps? with (\d+) atoms/))){if(cols&&run!==0){secs=Number(m[1]);ranks=Number(m[2]);footer=Number(m[3]);}cols=null;continue;}
  if((m=l.match(/^Performance:\s*([\d.eE+-]+) ns\/day/))&&run!==0)performance=Number(m[1]);
  if((m=l.match(/^Dangerous builds\s*=\s*(\d+)/))&&run!==0)dangerous=Number(m[1]);
  const f=l.split(/\s+/);
  if(f[0]==='Step'){
   if(run===0){cols=null;continue;}
   if(!f.includes('Temp')||new Set(f).size!==f.length)throw Error('Unsupported or ambiguous thermodynamic columns.');
   if(++tableCount>1)throw Error('More than one nonzero-run thermo table in this stage log; select a clean stage log.');
   cols=f;continue;
  }
  if(!cols)continue;
  if(f.length!==cols.length||!f.every(x=>number.test(x)&&finite(Number(x)))){if(/^WARNING\b/.test(l))continue;cols=null;continue;}
  const q=Object.fromEntries(cols.map((k,i)=>[k,Number(f[i])]));
  if(!Number.isSafeInteger(q.Step)||q.Step<0||q.Temp<0||(rows.length&&q.Step<=rows.at(-1).step))throw Error('Invalid or non-increasing thermo samples.');
  const atoms=q.Atoms??stage.atom_count;
  if(atoms!=null&&(!Number.isSafeInteger(atoms)||atoms<=0))throw Error('Invalid thermo atom count.');
  const r={step:q.Step,atoms:atoms??null};
  for(const [col,[key]] of Object.entries(fields)){
   if(!finite(q[col]))continue;
   if(['pe','ke','total'].includes(key)){if(atoms)r[key]=q[col]/atoms;}
   else if(key==='pressure')r[key]=q[col]/10000;
   else if(key.startsWith('s'))r[key]=-q[col]/10000;
   else r[key]=q[col];
  }
  if(finite(q.v_dl_pepa))r.pe=q.v_dl_pepa;
  if(finite(q.v_dl_etpa))r.total=q.v_dl_etpa;
  rows.push(r);if(rows.length>250000)throw Error('More than 250,000 samples. Select a smaller log.');
 }
 if(units!=='metal')throw Error('This analyzer currently supports LAMMPS metal units only.');
 if(!finite(dt)||dt<=0)throw Error('Missing or invalid MD timestep.');
 if(!rows.length)throw Error('No MD thermodynamic samples in this stage log.');
 rows.forEach(r=>r.time=(r.step-rows[0].step)*dt);
 const recorded=rows.at(-1).step-rows[0].step;
 if(!target&&stage.ensemble!=='NVE'&&finite(stage.temp)){
  target=[stage.temp,stage.kind==='annealing'||stage.ensemble==='Langevin'?Number(stage.endTemp):stage.temp];if(!target.every(finite))target=null;
 }
 const complete=warning.length===0&&footer===expected&&recorded===expected;
 return {stage,rows,dt,target,constantPressure,expected,recorded,complete,warning,secs,ranks,performance,dangerous};
}
async function discover(files){
 const all=new Map(files.map(f=>[path(f),f])),sets=[];
 // Leave established guided Quick Start imports unchanged.
 if(files.some(f=>f.name===root.QuickStart?.MANIFEST_NAME))return sets;
 const used=new Set();
 const metas=files.filter(f=>f.name==='metadata.json'&&f.size<4*1024*1024).sort((a,b)=>path(b).length-path(a).length);
 for(const f of metas){
  let m;try{m=JSON.parse(await f.text())}catch{continue;}
  if(m.schema!=='simsforge.results.v1'||!Array.isArray(m.design?.protocol))continue;
  const protocol=m.design.protocol, stages=protocol.map((s,i)=>({s,i})).filter(({s})=>kinds.has(s.kind)&&['NVT','NPT','NVE','Langevin'].includes(s.ensemble));
  if(!stages.length)continue;
  const prefix=path(f).slice(0,-'metadata.json'.length);
  const folders=new Set();
  for(const [p] of all)if(p.startsWith(prefix)&&p.endsWith('.log')){
   const tail=p.slice(prefix.length), folder=tail.slice(0,tail.lastIndexOf('/')+1);
   if(!folder||/^replicas\/R\d+\/$/.test(folder))folders.add(prefix+folder);
  }
  if(!folders.size)folders.add(prefix);
  for(const folder of folders){
   if(used.has(folder))continue;used.add(folder);
   for(const {s,i} of stages){
    const file=all.get(folder+stem(s,i)+'.log');
    sets.push({kind:'md',title:(folder||'Selected files').replace(/\/$/,'')+' · Stage '+(i+1)+' · '+s.ensemble+(s.kind==='loading'?' loading':''),folder,stage:{...s,atom_count:m.design.structure?.atom_count},index:i+1,file,metadata:m});
   }
  }
 }
 return sets;
}
async function read(d){if(!d.file)throw Error('Stage log not found. Enable the log data tool for this stage and import its results folder.');if(d.file.size>32*1024*1024)throw Error('MD log exceeds the 32 MiB browser limit.');return parse(await d.file.text(),d.stage);}
function stats(rows,key,start=0,end=Infinity){
 const a=rows.filter(r=>r.time>=start&&r.time<=end&&finite(r[key]));if(!a.length)return null;
 const n=a.length,mean=a.reduce((v,r)=>v+r[key],0)/n,tm=a.reduce((v,r)=>v+r.time,0)/n;
 let ss=0,tt=0,ty=0,lo=Infinity,hi=-Infinity;
 for(const r of a){const y=r[key]-mean,t=r.time-tm;ss+=y*y;tt+=t*t;ty+=t*y;lo=Math.min(lo,r[key]);hi=Math.max(hi,r[key]);}
 return {n,mean,sd:n>1?Math.sqrt(ss/(n-1)):null,min:lo,max:hi,slope:tt?ty/tt:null,delta:a.at(-1)[key]-a[0][key]};
}
root.SFMDResults={parse,discover,read,stats,fields,stem};if(typeof module!=='undefined')module.exports=root.SFMDResults;
})(globalThis);
