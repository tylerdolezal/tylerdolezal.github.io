/* Metadata-driven study analysis. Input is local; no records are uploaded. */
((root) => {
'use strict';
const MANIFEST='research-study.json', STATUS='replica-status.json', CSRO='csro.csv';
const MAX_FILE=16*1024*1024, MAX_ROWS=250000, MAX_TOTAL_CSV=64*1024*1024, MAX_REPLICAS=20;
const fail=m=>{throw Error(m)};
const integer=(v,min=0,max=Number.MAX_SAFE_INTEGER)=>Number.isSafeInteger(v)&&v>=min&&v<=max;
const finite=n=>typeof n==='number'&&Number.isFinite(n);
const filePath=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const plain=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
function normalizedPath(f){
 const path=filePath(f);
 if(typeof path!=='string'||path.length>1024||path.includes('\\')||path.split('/').some(x=>x===''||x==='.'||x==='..'))fail('Invalid study result file path.');
 return path;
}
async function read(f){
 if(!f||f.size>MAX_FILE)fail('A study result file is missing or exceeds 16 MiB.');
 const raw=await f.text();
 if(raw.length>MAX_FILE)fail('A study result file exceeds 16 MiB.');
 return raw;
}
async function json(f,n){
 const raw=await read(f);
 try{return JSON.parse(raw);}catch{fail(n+' is not valid JSON.');}
}
function validatePlan(m){
 if(m?.schema!=='simsforge.research-study.v1'||typeof m.exportId!=='string'||!/^[\w-]{1,120}$/.test(m.exportId))fail('Unsupported or invalid research study manifest.');
 if(!plain(m.objective)||!['csro','diagnostics'].includes(m.objective.id)||!plain(m.system)||!plain(m.system.typeMap))fail('Study intent or atom type metadata is missing.');
 if(!['single_job','seeded_replicas'].includes(m.execution))fail('Invalid study execution mode.');
 const single=m.execution==='single_job';
 if(!Array.isArray(m.replicas)||m.replicas.length<1||m.replicas.length>(single?1:MAX_REPLICAS)||m.replicas.some((r,i)=>r?.id!=='R'+String(i+1).padStart(2,'0')||(single?r.seed!==null:!integer(r.seed,1,2147483647)))||new Set(m.replicas.map(r=>r.seed)).size!==m.replicas.length)fail('Invalid or duplicate replica IDs or seeds in the study manifest.');
 if(!Array.isArray(m.protocol)||m.protocol.length===0||!m.protocol.every(s=>plain(s)&&typeof s.kind==='string'&&s.kind.length<80))fail('Study protocol is missing or invalid.');
 if(m.objective.id==='csro'){
  const o=m.objective;
  if(!Array.isArray(o.pair)||o.pair.length!==2||o.pair[0]===o.pair[1]||!o.pair.every(t=>integer(t,1)&&Object.hasOwn(m.system.typeMap,t))||!integer(o.shell,1,3)||!integer(o.burnInSweeps)||!integer(o.sampleEverySweeps,1)||!integer(m.system.atomCount,1)||single)fail('CSRO intent is missing a valid pair, shell, cadence, burn-in, or atom count.');
 }
 if(m.objective.id==='csro')csroSchedule(m);
 for(const [id,symbol] of Object.entries(m.system.typeMap))if(!/^[1-9]\d*$/.test(id)||typeof symbol!=='string'||!/^[A-Z][a-z]{0,2}$/.test(symbol))fail('Invalid element in the study atom-type map.');
 return m;
}
const statuses=new Set(['pending','running','complete','failed']);
function validateStatus(m,data){
 if(!data)return new Map();
 if(m.execution!=='seeded_replicas')fail('This job has no replica status contract.');
 if(data?.schema!=='simsforge.replica-status.v1'||data.exportId!==m.exportId||!Array.isArray(data.replicas)||data.replicas.length!==m.replicas.length)fail('Replica status does not match this study export.');
 const expected=new Map(m.replicas.map(r=>[r.id,r.seed])), rows=new Map();
 for(const row of data.replicas){
  if(!expected.has(row?.id)||expected.get(row.id)!==row.seed||rows.has(row.id)||!statuses.has(row.status))fail('Replica status has an invalid, unmatched, or duplicated row.');
  if(row.directory!=='replicas/'+row.id)fail('Invalid results directory for '+row.id+'.');
  if((row.status==='complete'&&row.returnCode!==0)||(row.returnCode!=null&&!integer(row.returnCode,-2147483648,2147483647)))fail('Invalid runtime return code for '+row.id+'.');
  rows.set(row.id,row);
 }
 return rows;
}
const regexNumber=/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i;
function numeric(v){
 const value=Number(v);
 return regexNumber.test(v)&&finite(value)?value:NaN;
}
function csroSchedule(m){
 const sampling=m.protocol.filter(s=>s.kind==='canonical_swap'),o=m.objective;
 if(sampling.length!==1||!integer(sampling[0].attempts,1)||!/^\d{3,}$/.test(o.stageId??'')||o.stageId!==sampling[0].id)fail('CSRO requires one canonical sampling stage with a planned attempt count.');
 const planned=Math.floor((Math.floor(sampling[0].attempts/m.system.atomCount)-o.burnInSweeps)/o.sampleEverySweeps);
 if(planned<1||planned>MAX_ROWS)fail('The study has no usable post-burn-in samples or exceeds the CSRO sample limit.');
 return planned;
}
function parseCsro(input,m){
 const lines=input.trim().split(/\r?\n/);
 if(lines.shift()!=='attempt,sweep,alpha,central_count,neighbor_fraction')fail('Unexpected CSRO CSV header.');
 const expected=csroSchedule(m);
 if(lines.length!==expected)fail('The number of CSRO samples does not match the planned sampling window ('+expected+' expected).');
 const n=m.system.atomCount,o=m.objective,rows=[];
 let mean=0;
 for(const line of lines){
  const cells=line.split(',');
  if(cells.length!==5)fail('Invalid CSRO sample row.');
  const [attempt,sweep,alpha,centralCount,neighborFraction]=cells.map(numeric);
  if(!integer(attempt,1)||!integer(sweep,1)||attempt/n!==sweep||sweep!==o.burnInSweeps+(rows.length+1)*o.sampleEverySweeps||
     !integer(centralCount,1,n)||!(neighborFraction>0&&neighborFraction<1)||!finite(alpha)||alpha>1+1e-10||
     alpha<1-1/neighborFraction-1e-10||Math.abs(neighborFraction*n-Math.round(neighborFraction*n))>1e-6||
     centralCount+Math.round(neighborFraction*n)>n||
     (rows.length&&(rows[0].centralCount!==centralCount||Math.abs(rows[0].neighborFraction-neighborFraction)>1e-12)))fail('CSRO samples disagree with attempt/sweep, burn-in, composition, or α limits.');
  rows.push({attempt,sweep,alpha,centralCount,neighborFraction});
  mean+=(alpha-mean)/rows.length;
 }
 return {rows,mean};
}
function summary(rows){
 const vals=rows.filter(r=>r.status==='complete'&&r.trace).map(r=>r.trace.mean);
 const count=vals.length,mean=count?vals.reduce((a,b)=>a+b,0)/count:null;
 return {count,mean,sd:count>1?Math.sqrt(vals.reduce((a,b)=>a+(b-mean)**2,0)/(count-1)):null};
}
async function importStudy(files){
 const manifestFiles=files.filter(f=>f.name===MANIFEST);
 if(!manifestFiles.length)return null;
 const preferred=manifestFiles.filter(f=>!/(^|\/)configuration\//.test(filePath(f)));
 const candidates=preferred.length?preferred:manifestFiles;
 if(candidates.length!==1)fail('Choose one study results folder at a time.');
 const mf=candidates[0],prefix=normalizedPath(mf).slice(0,-MANIFEST.length),manifest=validatePlan(await json(mf,MANIFEST));
 const indexed=new Map();
 for(const f of files){
  if(f.name!==STATUS&&f.name!==CSRO)continue;
  const path=normalizedPath(f);
  if(!path.startsWith(prefix))continue;
  if(indexed.has(path))fail('Duplicate study result file: '+f.name+'.');
  indexed.set(path,f);
 }
 const sf=indexed.get(prefix+STATUS);
 const status=validateStatus(manifest,sf?await json(sf,STATUS):null);
 let total=0;
 const rows=[];
 for(const r of manifest.replicas){
  const q=status.get(r.id);
  const row={id:r.id,seed:r.seed,status:q?.status??'unverified',returnCode:q?.returnCode,trace:null,note:q?.status==='failed'&&typeof q.error==='string'?q.error.slice(0,400):null};
  rows.push(row);
  if(manifest.objective.id!=='csro'||row.status!=='complete')continue;
  const dir=q.directory+'/';
  const f=indexed.get(prefix+dir+CSRO);
  if(!f){row.note='CSRO samples are missing.';continue;}
  try{
   total+=f.size;
   if(total>MAX_TOTAL_CSV)fail('Study exceeds the 64 MiB limit for CSRO traces.');
   row.trace=parseCsro(await read(f),manifest);
  }catch(e){row.note=e.message||'Could not validate CSRO samples.';}
 }
 return {manifest,rows,summary:summary(rows),hasStatus:!!sf};
}
const api={MANIFEST,STATUS,CSRO,validatePlan,validateStatus,parseCsro,summary,importStudy};
if(typeof module!=='undefined')module.exports=api;
root.SFResearchResults=api;
})(globalThis);
