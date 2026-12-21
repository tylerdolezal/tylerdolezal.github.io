/* Warren–Cowley chemical short-range order on periodic FCC/BCC bulk.
   Fixed shell windows and exact coordination prevent quietly analyzing a different lattice.
   Cell-linked neighbor search is linear in atom count at bounded density. */
(function(root){
'use strict';
const SHELLS={FCC:[[Math.SQRT1_2,12],[1,6],[Math.sqrt(1.5),24]],BCC:[[Math.sqrt(3)/2,8],[1,6],[Math.SQRT2,12]]};
const cap=200000, finite=Number.isFinite;
function check(ok,message){if(!ok)throw Error(message);}
function boxAndAtoms(bounds,atomRows,count,columns){
 check(Number.isSafeInteger(count)&&count>=2&&count<=cap&&atomRows.length===count,'Expected 2–200,000 atoms and an exact atom count.');
 check(bounds.length===3&&bounds.every(b=>b.length===2&&b.every(finite)&&b[1]>b[0]),'Only finite orthogonal cells are supported.');
 const xyz=new Float64Array(count*3),types=new Int32Array(count),ids=new Set();
 for(let i=0;i<count;i++){
  const cells=atomRows[i].trim().split(/\s+/);
  check(cells.length>Math.max(...columns),'Incomplete atomic coordinate row.');
  const [id,t,x,y,z]=columns.map(j=>Number(cells[j]));
  check(Number.isSafeInteger(id)&&id>0&&!ids.has(id)&&Number.isInteger(t)&&t>0&&t<=2147483647&&[x,y,z].every(finite),'Invalid or duplicated atomic ID, type, or coordinates.');
  ids.add(id);types[i]=t;xyz.set([x,y,z],i*3);
 }
 return {xyz,types,bounds};
}
function parseDump(text){
 const lines=text.trim().split(/\r?\n/);
 check(lines[0]?.trim()==='ITEM: TIMESTEP'&&lines[2]?.trim()==='ITEM: NUMBER OF ATOMS'&&lines[4]?.trim()==='ITEM: BOX BOUNDS pp pp pp','CSRO requires a single orthogonal 3D-periodic LAMMPS snapshot.');
 const n=Number(lines[3]),bounds=lines.slice(5,8).map(l=>l.trim().split(/\s+/).map(Number));
 const h=lines[8]?.trim().split(/\s+/)||[];
 check(h[0]==='ITEM:'&&h[1]==='ATOMS','Missing atomic snapshot header.');
 const cols=['id','type','x','y','z'].map(k=>h.slice(2).indexOf(k));
 check(cols.every(c=>c>=0),'Snapshot must include id type x y z (Cartesian).');
 return boxAndAtoms(bounds,lines.slice(9),n,cols);
}
function parseData(text,periodic){
 check(periodic,'A LAMMPS data file does not encode PBC. Import the full results metadata or a periodic dump.');
 const lines=text.split(/\r?\n/);let n=null,atoms=-1;const bounds=[null,null,null];
 for(let i=0;i<lines.length;i++){
  const l=lines[i].trim();
  if(/^Atoms(?:\s*#\s*atomic)?$/.test(l)){atoms=i+1;break;}
  if(/^Atoms\b/.test(l))throw Error('Only LAMMPS atomic-style data files are supported.');
  const count=l.match(/^(\d+)\s+atoms(?:\s|$)/);if(count)n=Number(count[1]);
  const b=l.match(/^(\S+)\s+(\S+)\s+([xyz])lo\s+\3hi(?:\s|$)/);
  if(b)bounds['xyz'.indexOf(b[3])]=[Number(b[1]),Number(b[2])];
  if(/\b(?:xy\s+xz\s+yz|avec|bvec|cvec|abc\s+origin)\b/.test(l))throw Error('Triclinic data files are not supported for bulk CSRO.');
 }
 check(atoms>=0&&bounds.every(Boolean)&&Number.isSafeInteger(n)&&n>=2&&n<=cap,'Missing atomic section, orthogonal box, or valid atom count.');
 const atomic=[];
 for(let i=atoms;i<lines.length&&atomic.length<n;i++){
  const l=lines[i].split('#')[0].trim();if(!l)continue;
  check(l.split(/\s+/).length===5||l.split(/\s+/).length===8,'Unexpected atomic-style data row.');atomic.push(l);
 }
 return boxAndAtoms(bounds,atomic,n,[0,1,2,3,4]);
}
function effectiveLattice(frame,parent){
 const n=frame.types.length, lengths=frame.bounds.map(b=>b[1]-b[0]);
 const basis=parent==='FCC'?4:parent==='BCC'?2:0;
 check(basis>0,'Choose FCC or BCC.');
 const a=Math.cbrt(basis*lengths.reduce((x,y)=>x*y,1)/n);
 check(finite(a)&&a>0,'Invalid snapshot lattice parameter.');
 return a;
}
function matrix(frame,parent,a,shell,expected){
 const {xyz,types,bounds}=frame, n=types.length, spec=SHELLS[parent]?.[shell-1];
 if(a==null)a=effectiveLattice(frame,parent);
 check(spec&&finite(a)&&a>0,'Choose FCC/BCC, shell 1–3 and a positive lattice parameter.');
 const inferred=effectiveLattice(frame,parent);
 const [factor,z]=spec,lo=factor*a*.95,hi=factor*a*1.05,lo2=lo*lo,hi2=hi*hi;
 const lengths=bounds.map(b=>b[1]-b[0]);check(lengths.every(l=>l>2*hi),'The shell must fit strictly within half of every periodic box dimension.');
 const counts=new Map();for(const t of types)counts.set(t,(counts.get(t)||0)+1);
 if(expected){
  const active=Object.entries(expected).filter(([,v])=>v>0);
  check(active.length===counts.size&&active.every(([t,v])=>counts.get(Number(t))===v),'Snapshot populations differ from the accepted state at this attempt.');
 }
 const species=[...counts.keys()].sort((a,b)=>a-b);
 check(species.length<=32,'CSRO supports at most 32 populated atom types.');
 const byType=new Map(species.map((t,i)=>[t,i])),m=species.length,pairs=new Float64Array(m*m);
 const dims=lengths.map(l=>Math.max(2,Math.floor(l/hi)));
 check(dims.every(d=>Number.isSafeInteger(d)&&d<=2147483647)&&dims.reduce((a,b)=>a*b,1)<Number.MAX_SAFE_INTEGER,'Cell dimensions exceed the neighbor-index range.');
 const bins=new Map(), coords=new Int32Array(3*n),wrap=new Float64Array(xyz.length),key=(i,j,k)=>(i*dims[1]+j)*dims[2]+k;
 for(let i=0;i<n;i++){
  for(let d=0;d<3;d++){
   const L=lengths[d],x=xyz[3*i+d]-bounds[d][0],v=((x%L)+L)%L;
   wrap[3*i+d]=v;coords[3*i+d]=Math.min(dims[d]-1,Math.floor(v/L*dims[d]));
  }
  const k=key(coords[3*i],coords[3*i+1],coords[3*i+2]);
  if(!bins.has(k))bins.set(k,[]);bins.get(k).push(i);
 }
 for(let i=0;i<n;i++){
  const ti=byType.get(types[i]),cells=new Set();let degree=0;
  for(let di=-1;di<=1;di++)for(let dj=-1;dj<=1;dj++)for(let dk=-1;dk<=1;dk++){
   const ds=[di,dj,dk],c=ds.map((v,d)=>(coords[3*i+d]+v+dims[d])%dims[d]);cells.add(key(...c));
  }
  for(const k of cells)for(const j of bins.get(k)||[]){
   if(j===i)continue;let d2=0;
   for(let d=0;d<3;d++){let delta=wrap[3*j+d]-wrap[3*i+d];delta-=lengths[d]*Math.round(delta/lengths[d]);d2+=delta*delta;}
   if(d2>=lo2&&d2<=hi2){degree++;pairs[ti*m+byType.get(types[j])]++;}
  }
  check(degree===z,'Shell '+shell+' is not resolved at all sites: expected '+z+' '+parent+' neighbors within ±5% of '+(factor*a).toFixed(4)+' Å, found '+degree+'.');
 }
 return {species,counts:Object.fromEntries(counts),coordination:z,radius:a*factor,latticeParameterA:a,inferredLatticeParameterA:inferred,
  alpha:species.map((t,i)=>species.map((u,j)=>1-(pairs[i*m+j]/(counts.get(t)*z))/(counts.get(u)/n)))};
}
const api={parseDump,parseData,matrix,effectiveLattice};
if(typeof module!=='undefined')module.exports=api;
if(typeof root.postMessage==='function'&&!root.document)root.onmessage=async e=>{
 const {tasks,parent,a,shell}=e.data;
 for(let i=0;i<tasks.length;i++){
  const t=tasks[i];
  try{
   check(t.file.size<=128*1024*1024,'Snapshot exceeds the 128 MiB limit.');
   const raw=await t.file.text(),frame=t.file.name.endsWith('.dump')?parseDump(raw):parseData(raw,t.periodic);
   root.postMessage({type:'frame',id:t.id,attempt:t.attempt,final:t.final,result:matrix(frame,parent,a,shell,t.expected),done:i+1,total:tasks.length});
  }catch(error){root.postMessage({type:'frame',id:t.id,attempt:t.attempt,final:t.final,error:error.message,done:i+1,total:tasks.length});}
 }
 root.postMessage({type:'done'});
};
})(globalThis);
