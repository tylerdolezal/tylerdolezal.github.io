/* Conservative local-geometry comparison for single-adsorbate, orthogonal slabs. */
(function(root){
'use strict';
const path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
const norm=v=>Math.hypot(...v), finite=Number.isFinite;
const countsKey=r=>JSON.stringify(Object.entries(r.counts||{}).filter(([,n])=>n>0).sort(([a],[b])=>a.localeCompare(b)));
function parse(text,mapping,boundary){
 if(!Array.isArray(boundary)||boundary.length!==3)throw Error('Missing boundary conditions.');
 const bounds={},atoms=new Map();let inAtoms=false,n=null;
 for(const [i,raw] of text.split(/\r?\n/).entries()){
  if(!i)continue;const [line0,c='']=raw.split('#',2),line=line0.trim();if(!line)continue;
  let m;if((m=line.match(/^(\d+) atoms$/))){n=Number(m[1]);continue;}
  if((m=line.match(/^(\S+)\s+(\S+)\s+([xyz])lo\s+\3hi$/))){bounds[m[3]]=[+m[1],+m[2]];continue;}
  if(/\bxy xz yz$|\bavec$|\bbvec$|\bcvec$/.test(line))throw Error('Triclinic cells are not supported by the site scanner.');
  if(/^Atoms$/.test(line)){if(c.trim()&&c.trim()!=='atomic')throw Error('Only atomic-style data are supported.');inAtoms=true;continue;}
  if(!inAtoms)continue;if(/^[A-Za-z]/.test(line)){inAtoms=false;continue;}
  const a=line.split(/\s+/).map(Number),[id,t,...p]=a;
  if(![5,8].includes(a.length)||!a.every(finite)||!Number.isSafeInteger(id)||id<1||atoms.has(id)||!mapping[t-1])throw Error('Invalid atom ID, type, or coordinate.');
  atoms.set(id,{id,element:mapping[t-1],p:p.slice(0,3)});
 }
 const box=['x','y','z'].map(k=>bounds[k]);if(!n||n!==atoms.size||box.some(a=>!a||a.some(x=>!finite(x))||a[1]<=a[0]))throw Error('Incomplete atomic data file.');
 return {atoms,box,length:box.map(([l,h])=>h-l),boundary};
}
function delta(a,b,cell){return a.map((x,i)=>{let d=x-b[i];if(cell.boundary[i]==='p')d-=Math.round(d/cell.length[i])*cell.length[i];return d;});}
function compatible(a,b,tol=.02){return a.boundary.join('')===b.boundary.join('')&&a.length.every((x,i)=>Math.abs(x-b.length[i])<=tol);}
function checkCounts(data,row){const c={};for(const a of data.atoms.values())c[a.element]=(c[a.element]||0)+1;if(data.atoms.size!==row.atom_count||countsKey({counts:c})!==countsKey(row))throw Error('Structure atom counts do not match '+row.id+'.');}
function added(decorated,clean){const changed=Object.keys(decorated.counts).filter(e=>(decorated.counts[e]||0)!==(clean.counts[e]||0));if(changed.length!==1||(decorated.counts[changed[0]]-(clean.counts[changed[0]]||0))!==1||clean.counts[changed[0]])throw Error('Scanner requires one adsorbate of a species absent from the clean host.');return changed[0];}
function local(data,solute,radius=4){
 const atoms=[...data.atoms.values()],ads=atoms.filter(a=>a.element===solute);
 if(ads.length!==1)throw Error('Single adsorbate required.');
 const atom=ads[0];
 const neighbors=atoms.filter(a=>a.id!==atom.id).map(a=>({element:a.element,id:a.id,v:delta(a.p,atom.p,data)})).map(a=>({...a,d:norm(a.v)})).filter(a=>a.d<=radius+.2).sort((a,b)=>a.d-b.d);
 if(neighbors.filter(a=>a.d<=radius).length<4)throw Error('Not enough surrounding host atoms for a local geometry check.');
 return {atom,neighbors};
}
// Match local host vectors under in-plane reflections and 180° rotation. When
// in-plane box lengths agree, also test axis exchange (90° / diagonal reflection).
// This is local congruence, NOT a crystallographic symmetry or basin proof.
function compare(a,b,cell,tol=.12,radius=4){
 const periodic=cell.boundary.map((x,i)=>x==='p'?i:-1).filter(i=>i>=0);
 if(periodic.length!==2)throw Error('Scanner requires exactly two periodic slab axes.');
 const [u,v]=periodic,normal=[0,1,2].find(i=>i!==u&&i!==v);
 const transforms=[];for(const swap of [false,true]){if(swap&&Math.abs(cell.length[u]-cell.length[v])>.02)continue;for(const su of [-1,1])for(const sv of [-1,1])transforms.push({swap,su,sv});}
 let best=Infinity,operation=null;
 for(const t of transforms){
  const mapped=a.neighbors.map(n=>{const p=[...n.v];p[u]=t.su*n.v[t.swap?v:u];p[v]=t.sv*n.v[t.swap?u:v];p[normal]=n.v[normal];return {...n,v:p};});
  // Symmetric nearest-vector residual, restricted to the radius with a buffer
  // for relaxed atoms that move through the cutoff. Distinct vectors are > tol apart.
  const match=(x,y)=>{let max=0;for(const n of x.filter(n=>n.d<=radius)){let min=Infinity;for(const m of y)if(n.element===m.element)min=Math.min(min,norm(n.v.map((p,i)=>p-m.v[i])));max=Math.max(max,min);}return max;};
  const score=Math.max(match(mapped,b.neighbors),match(b.neighbors,mapped));if(score<best){best=score;operation=t;}
 }
 return {residual:best,equivalent:best<=tol,operation};
}
function hostEqual(a,b,tol=.02){
 if(!compatible(a,b,tol)||a.atoms.size!==b.atoms.size)return false;
 for(const [id,aa] of a.atoms){const bb=b.atoms.get(id);if(!bb||aa.element!==bb.element||norm(delta(aa.p,bb.p,b))>tol)return false;}
 return true;
}
function migration(initial,final,solute){
 if(!compatible(initial,final))throw Error('Cell changed; initial/final registration withheld.');
 const a=local(initial,solute),b=local(final,solute);
 if(a.atom.id!==b.atom.id)throw Error('Adsorbate atom ID changed.');
 // Remove host rigid translation using mean minimum-image displacement.
 const shift=[0,0,0];let count=0;
 for(const [id,at] of initial.atoms){if(id===a.atom.id)continue;const bt=final.atoms.get(id);if(!bt||at.element!==bt.element)throw Error('Host atom IDs or species changed.');const d=delta(bt.p,at.p,final);for(let i=0;i<3;i++)shift[i]+=d[i];count++;}
 const displacement=delta(b.atom.p,a.atom.p,final).map((x,i)=>x-shift[i]/count);
 const lateral=Math.hypot(...displacement.filter((_,i)=>final.boundary[i]==='p')),normal=displacement[final.boundary.indexOf('f')>=0?final.boundary.indexOf('f'):final.boundary.findIndex(v=>v!=='p')];
 return {initial:a.atom.p,final:b.atom.p,lateral,normal,displacement,norm:norm(displacement)};
}
async function originalFiles(files,doc){
 // Only match an explicitly identified originating export, never a loose case ID.
 const all=new Map(files.map(f=>[path(f),f]));
 const manifests=files.filter(f=>f.name==='energy-comparison.json'&&path(f).endsWith('/configuration/energy-comparison.json'));
 for(const f of manifests){
  const base=path(f).slice(0,-'configuration/energy-comparison.json'.length);
  const meta=all.get(base+'results/metadata.json')||all.get(base+'configuration/project-stage.json');
  if(!meta||!doc.exportId)continue;
  let m,c;try{m=JSON.parse(await meta.text());c=JSON.parse(await f.text())}catch{continue;}
  if((m.exportId??m.projectStage?.exportId)!==doc.exportId||c.schema!=='simsforge.energy-comparison.v1'||c.cases?.length!==doc.cases.length)continue;
  if(!c.cases.every((r,i)=>r.id===doc.cases[i].id&&r.label===doc.cases[i].label&&countsKey(r)===countsKey(doc.cases[i])))continue;
  return new Map(c.cases.map(r=>[r.id,all.get(base+'configuration/comparison/'+r.id+'.data')]).filter(([,f])=>f));
 }
 throw Error('No original job with the same export ID and matching case manifest was found.');
}
async function scan(set,relationships,{originals=new Map(),tol=.12,energyTol=.001}={}){
 const {doc,files}=set,rootPath=set.name.slice(0,-'energy-comparison.json'.length),mapping=doc.energy_model?.atom_type_mapping;
 if(!Array.isArray(mapping)||!mapping.length)throw Error('Atom-type mapping is missing from the comparison metadata.');
 const all=new Map(files.map(f=>[path(f),f])),cache=new Map();
 async function load(row,which){
  const key=row.id+which;if(cache.has(key))return cache.get(key);
  const f=all.get(rootPath+'comparisons/'+row.id+'/'+which+'.data')||(which==='initial'?originals.get(row.id):null);
  if(!f)return null;if(f.size>32*1024*1024)throw Error('Atomic data exceeds the scanner’s 32 MiB per-file limit.');
  const d=parse(await f.text(),mapping,row.boundary??doc.boundary);checkCounts(d,row);cache.set(key,d);return d;
 }
 const entries=[];
 for(const r of relationships.filter(r=>r.spec.kind==='adsorption'&&!r.error&&r.balanced)){
  const a=doc.cases.find(c=>c.id===r.spec.a),b=doc.cases.find(c=>c.id===r.spec.b),c=doc.cases.find(c=>c.id===r.spec.c);
  const result={caseId:a.id,label:a.label,clean:b.label,value:r.value,reference:c.label};
  try{
   result.species=added(a,b);
   if(a.geometry!=='slab'||b.geometry!=='slab'||a.status!=='converged'||b.status!=='converged'||a.relax!=='fixed'||b.relax!=='fixed'||(a.boundary??doc.boundary).filter(x=>x==='p').length!==2)throw Error('Only converged fixed-cell slabs with two periodic axes are supported.');
   const final=await load(a,'final'),clean=await load(b,'final');
   if(!final||!clean)throw Error('Import the decorated and clean final.data files in their case folders.');
   if(!compatible(final,clean))throw Error('Decorated and clean cells differ.');
   result.local=local(final,result.species);result.cell=final;result.cleanStructure=clean;result.reservoirEnergy=c.energy_eV/c.atom_count;result.reservoirCount=c.atom_count;
   const initial=await load(a,'initial');
   if(initial){try{result.migration=migration(initial,final,result.species);}catch(e){result.initialError=e.message;}}
   else result.initialError='Original input not imported.';
  }catch(e){result.error=e.message;}
  entries.push(result);
 }
 const pairs=[];
 for(let i=0;i<entries.length;i++)for(let j=i+1;j<entries.length;j++){
  const a=entries[i],b=entries[j];if(a.error||b.error||a.species!==b.species||a.reservoirCount!==b.reservoirCount||Math.abs(a.reservoirEnergy-b.reservoirEnergy)>1e-7||!hostEqual(a.cleanStructure,b.cleanStructure))continue;
  // Compare both near and non-near energies; disclose the tolerance and difference.
  const e=Math.abs(a.value-b.value),g=compare(a.local,b.local,a.cell,tol);
  pairs.push({a:a.caseId,b:b.caseId,energyDifference:e,nearEnergy:e<=energyTol,...g});
 }
 return {entries:entries.map(({cell,cleanStructure,local,...r})=>({...r,final:local?.atom.p,nearest:local?.neighbors.slice(0,4).map(n=>({element:n.element,distance:n.d}))})),pairs};
}
root.SFAdsorptionScan={parse,delta,compare,migration,hostEqual,scan,originalFiles};if(typeof module!=='undefined')module.exports=root.SFAdsorptionScan;
})(globalThis);
