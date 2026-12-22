/* Warren–Cowley chemical short-range order on periodic FCC/BCC bulk.
   Fixed shell windows and exact coordination prevent quietly analyzing a different lattice.
   Cell-linked neighbor search is linear in atom count at bounded density. */
(function(root){
'use strict';
// Distances in units of a, coordination by central-site family (host neighbors only).
const SHELLS={FCC:{host:[[Math.SQRT1_2,12],[1,6],[Math.sqrt(1.5),24]],oct:[[.5,6],[Math.sqrt(3)/2,8],[Math.sqrt(5)/2,24]],tet:[[Math.sqrt(3)/4,4],[Math.sqrt(11)/4,12],[Math.sqrt(19)/4,12]]},
 BCC:{host:[[Math.sqrt(3)/2,8],[1,6],[Math.SQRT2,12]],oct:[[.5,2],[Math.SQRT1_2,4],[Math.sqrt(5)/2,8]],tet:[[Math.sqrt(5)/4,4],[Math.sqrt(13)/4,4],[Math.sqrt(21)/4,8]]}};
const BASIS={FCC:{host:[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]],oct:[[.5,0,0],[0,.5,0],[0,0,.5],[.5,.5,.5]],tet:[]},
 BCC:{host:[[0,0,0],[.5,.5,.5]],oct:[],tet:[]}};
for(const x of [.25,.75])for(const y of [.25,.75])for(const z of [.25,.75])BASIS.FCC.tet.push([x,y,z]);
for(let d=0;d<3;d++){
 const o=[0,0,0],p=[.5,.5,.5];o[d]=.5;p[d]=0;BASIS.BCC.oct.push(o,p);
 for(const q of [.25,.75])for(const flip of [false,true]){const t=[0,0,0];t[(d+1)%3]=flip?.5:q;t[(d+2)%3]=flip?q:.5;BASIS.BCC.tet.push(t);}
}
const cap=200000, finite=Number.isFinite;
function check(ok,message){if(!ok)throw Error(message);}
function boxAndAtoms(bounds,atomRows,count,columns){
 check(Number.isSafeInteger(count)&&count>=2&&count<=cap&&atomRows.length===count,'Expected 2–200,000 atoms and an exact atom count.');
 check(bounds.length===3&&bounds.every(b=>b.length===2&&b.every(finite)&&b[1]>b[0]),'Only finite orthogonal cells are supported.');
 const xyz=new Float64Array(count*3),types=new Int32Array(count),ids=new Set(),atomIds=new Float64Array(count);
 for(let i=0;i<count;i++){
  const cells=atomRows[i].trim().split(/\s+/);
  check(cells.length>Math.max(...columns),'Incomplete atomic coordinate row.');
  const [id,t,x,y,z]=columns.map(j=>Number(cells[j]));
  check(Number.isSafeInteger(id)&&id>0&&!ids.has(id)&&Number.isInteger(t)&&t>0&&t<=2147483647&&[x,y,z].every(finite),'Invalid or duplicated atomic ID, type, or coordinates.');
  ids.add(id);atomIds[i]=id;types[i]=t;xyz.set([x,y,z],i*3);
 }
 return {xyz,types,bounds,ids:atomIds};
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
function effectiveLattice(frame,parent,hostCount=frame.types.length){
 const lengths=frame.bounds.map(b=>b[1]-b[0]),basis=BASIS[parent]?.host.length;
 check(basis>0&&Number.isSafeInteger(hostCount)&&hostCount>0,'Choose FCC or BCC with a valid host count.');
 const a=Math.cbrt(basis*lengths.reduce((x,y)=>x*y,1)/hostCount);
 check(finite(a)&&a>0,'Invalid snapshot lattice parameter.');
 return a;
}
// Site-aware canonical preserves original host IDs; interstitial IDs may move
// between oct/tet sites. Resolve their *current* family from snapshot positions.
function classify(frame,parent,info){
 const n=frame.types.length;
 if(!info)return {families:new Array(n).fill('host'),hostCount:n};
 const h=info.host_atom_count,g=info.grid,basis=BASIS[parent];
 check(info.schema==='simsforge.crystal-interstitials.v1'&&basis&&Number.isSafeInteger(h)&&h>0&&h<=n&&frame.ids&&Array.isArray(g?.repeats)&&g.repeats.length===3&&g.repeats.every(x=>Number.isSafeInteger(x)&&x>0),'Decorated crystal requires its original host-ID and periodic site-grid metadata.');
 const repeats=g.repeats,cells=repeats.reduce((a,b)=>a*b,1);
 check(h===cells*basis.host.length,'Host count does not match the parent lattice grid.');
 const lengths=frame.bounds.map(b=>b[1]-b[0]),cell=lengths.map((L,d)=>L/repeats[d]),a=effectiveLattice(frame,parent,h);
 check(cell.every(v=>Math.abs(v/a-1)<=.05),'Snapshot cell is not approximately cubic per repeat; isotropic shell analysis is unsupported.');
 const families=[],occupied=new Set();let hostCount=0;
 for(let i=0;i<n;i++){
  const isHost=frame.ids[i]<=h;let best=null,error=Infinity;
  const f=cell.map((v,d)=>(frame.xyz[i*3+d]-frame.bounds[d][0])/v);
  for(const family of isHost?['host']:['oct','tet'])for(const [index,p] of basis[family].entries()){
   const k=f.map((x,d)=>Math.round(x-p[d]));
   const d2=f.reduce((sum,x,d)=>sum+((x-p[d]-k[d])*cell[d]/a)**2,0);
   if(d2<error){error=d2;best={family,index,k};}
  }
  check(best&&error<=.08**2,'Atom '+frame.ids[i]+' does not resolve to its expected host/interstitial site family within 0.08a.');
  const key=[best.family,best.index,...best.k.map((x,d)=>((x%repeats[d])+repeats[d])%repeats[d])].join(':');
  check(!occupied.has(key),'Multiple atoms map to one ideal lattice site.');occupied.add(key);
  families.push(best.family);if(isHost)hostCount++;
 }
 check(hostCount===h,'Snapshot host IDs do not match the original host count.');
 return {families,hostCount};
}
function matrix(frame,parent,a,shell,expected,info=null,family='host',classification=null){
 const {xyz,types,bounds}=frame, n=types.length, spec=SHELLS[parent]?.[family]?.[shell-1];
 const {families,hostCount}=classification??classify(frame,parent,info);
 const inferred=effectiveLattice(frame,parent,hostCount);
 if(a==null)a=inferred;
 check(spec&&finite(a)&&a>0,'Choose FCC/BCC, shell 1–3 and a positive lattice parameter.');
 const [factor,z]=spec,lo=factor*a*.95,hi=factor*a*1.05,lo2=lo*lo,hi2=hi*hi;
 const lengths=bounds.map(b=>b[1]-b[0]);check(lengths.every(l=>l>2*hi),'The shell must fit strictly within half of every periodic box dimension.');
 const counts=new Map(),hostCounts=new Map(),centralCounts=new Map();
 for(let i=0;i<n;i++){const t=types[i];counts.set(t,(counts.get(t)||0)+1);if(families[i]==='host')hostCounts.set(t,(hostCounts.get(t)||0)+1);if(families[i]===family)centralCounts.set(t,(centralCounts.get(t)||0)+1);}
 if(expected){
  const active=Object.entries(expected).filter(([,v])=>v>0);
  check(active.length===counts.size&&active.every(([t,v])=>counts.get(Number(t))===v),'Snapshot populations differ from the accepted state at this attempt.');
 }
 const centralSpecies=[...centralCounts.keys()].sort((a,b)=>a-b),neighborSpecies=[...hostCounts.keys()].sort((a,b)=>a-b);
 const species=[...new Set([...centralSpecies,...neighborSpecies])].sort((a,b)=>a-b);
 check(species.length<=32,'CSRO supports at most 32 populated atom types.');
 if(!centralSpecies.length)return {family,empty:true,centralSpecies,neighborSpecies,hostCount,coordination:z,radius:a*factor,latticeParameterA:a,inferredLatticeParameterA:inferred,species,alpha:[]};
 const byType=new Map(species.map((t,i)=>[t,i])),m=species.length,pairs=new Float64Array(m*m);
 const dims=lengths.map(l=>Math.max(2,Math.floor(l/hi)));
 check(dims.every(d=>Number.isSafeInteger(d)&&d<=2147483647)&&dims.reduce((a,b)=>a*b,1)<Number.MAX_SAFE_INTEGER,'Cell dimensions exceed the neighbor-index range.');
 const bins=new Map(), coords=new Int32Array(3*n),wrap=new Float64Array(xyz.length),key=(i,j,k)=>(i*dims[1]+j)*dims[2]+k;
 for(let i=0;i<n;i++){
  for(let d=0;d<3;d++){
   const L=lengths[d],x=xyz[3*i+d]-bounds[d][0],v=((x%L)+L)%L;
   wrap[3*i+d]=v;coords[3*i+d]=Math.min(dims[d]-1,Math.floor(v/L*dims[d]));
  }
  if(families[i]==='host'){const k=key(coords[3*i],coords[3*i+1],coords[3*i+2]);
  if(!bins.has(k))bins.set(k,[]);bins.get(k).push(i);}
 }
 for(let i=0;i<n;i++){
  if(families[i]!==family)continue;
  const ti=byType.get(types[i]),cells=new Set();let degree=0;
  for(let di=-1;di<=1;di++)for(let dj=-1;dj<=1;dj++)for(let dk=-1;dk<=1;dk++){
   const ds=[di,dj,dk],c=ds.map((v,d)=>(coords[3*i+d]+v+dims[d])%dims[d]);cells.add(key(...c));
  }
  for(const k of cells)for(const j of bins.get(k)||[]){
   if(j===i)continue;let d2=0;
   for(let d=0;d<3;d++){let delta=wrap[3*j+d]-wrap[3*i+d];delta-=lengths[d]*Math.round(delta/lengths[d]);d2+=delta*delta;}
   if(d2>=lo2&&d2<=hi2){degree++;pairs[ti*m+byType.get(types[j])]++;}
  }
  check(degree===z,'Shell '+shell+' is not resolved at all sites: expected '+z+' '+parent+' host neighbors within ±5% of '+(factor*a).toFixed(4)+' Å, found '+degree+'.');
 }
 return {family,species,centralSpecies,neighborSpecies,hostCount,counts:Object.fromEntries(counts),centralCounts:Object.fromEntries(centralCounts),hostCounts:Object.fromEntries(hostCounts),coordination:z,radius:a*factor,latticeParameterA:a,inferredLatticeParameterA:inferred,
  alpha:species.map((t,i)=>species.map((u,j)=>centralCounts.has(t)&&hostCounts.has(u)?1-(pairs[i*m+j]/(centralCounts.get(t)*z))/(hostCounts.get(u)/hostCount):null))};
}
const api={parseDump,parseData,matrix,effectiveLattice,classify,SHELLS};
if(typeof module!=='undefined')module.exports=api;
if(typeof root.postMessage==='function'&&!root.document)root.onmessage=async e=>{
 const {tasks,parent,a,shells=[e.data.shell],families=['host'],info=null}=e.data;
 const total=tasks.length*shells.length*families.length;let done=0;
 for(const t of tasks){
  let frame,classification,parseError;
  try{
   check(t.file.size<=128*1024*1024,'Snapshot exceeds the 128 MiB limit.');
   const raw=await t.file.text();frame=t.file.name.endsWith('.dump')?parseDump(raw):parseData(raw,t.periodic);classification=classify(frame,parent,info);
   if(info&&t.expectedFamilies){
    for(const family of ['oct','tet']){const actual={};for(let j=0;j<frame.types.length;j++)if(classification.families[j]===family)actual[frame.types[j]]=(actual[frame.types[j]]||0)+1;
     const expected=Object.entries(t.expectedFamilies[family]??{}).filter(([,n])=>n>0);check(expected.length===Object.keys(actual).length&&expected.every(([type,n])=>actual[type]===n),'Final '+family+' populations disagree with the stage summary.');}
   }
  }catch(error){parseError=error.message;}
  for(const shell of shells)for(const family of families){
   const base={type:'frame',id:t.id,attempt:t.attempt,final:t.final,family,shell,done:++done,total};
   try{if(parseError)throw Error(parseError);root.postMessage({...base,result:matrix(frame,parent,a,shell,t.expected,info,family,classification)});}
   catch(error){root.postMessage({...base,error:error.message});}
  }
 }
 root.postMessage({type:'done'});
};
})(globalThis);
