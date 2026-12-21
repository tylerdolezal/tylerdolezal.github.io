/* Ideal parent-lattice interstitial sublattices in crystalLab's orthogonal cells. */
(function(root){
'use strict';
const families=['oct','tet'],names={oct:'Octahedral',tet:'Tetrahedral'};
const FCC={oct:[[.5,0,0],[0,.5,0],[0,0,.5],[.5,.5,.5]],tet:[]};
for(const x of [.25,.75])for(const y of [.25,.75])for(const z of [.25,.75])FCC.tet.push([x,y,z]);
const BCC={oct:[],tet:[]};
for(let axis=0;axis<3;axis++){
 const a=[0,0,0],b=[.5,.5,.5];a[axis]=.5;b[axis]=0;BCC.oct.push(a,b);
 for(const quarter of [.25,.75])for(const halfFirst of [false,true]){
  const t=[0,0,0];t[axis]=0;t[(axis+1)%3]=halfFirst?.5:quarter;t[(axis+2)%3]=halfFirst?quarter:.5;BCC.tet.push(t);
 }
}
// AB stacking, using the same rectangular four-host basis as geometry.js.
// Octahedra occupy the unfilled hollow columns; tetrahedra occupy the ideal
// 1/8 and 3/8 offsets between planes (affinely strained when c/a is edited).
const HCP={oct:[],tet:[]};
const A=[[0,0],[.5,.5]],B=[[.5,1/6],[0,2/3]],C=[[0,1/3],[.5,5/6]];
for(const q of C)for(const z of [.25,.75])HCP.oct.push([...q,z]);
for(const q of B)for(const z of [.125,.875])HCP.tet.push([...q,z]);
for(const q of A)for(const z of [.375,.625])HCP.tet.push([...q,z]);
const templates={FCC,BCC,HCP};
function describe(c,u){
 if(c.mode!=='bulk'||!templates[c.parent]||![c.nx,c.ny,c.nz].every(x=>Number.isSafeInteger(x)&&x>0&&x<=200))throw Error('Interstitial alloying requires a valid periodic bulk crystal.');
 const multiplier=c.prototype==='D019'?[2,2,1]:['D03','L21'].includes(c.prototype)?[2,2,2]:c.prototype==='D022'?[1,1,2]:[1,1,1];
 const repeats=[c.nx,c.ny,c.nz].map((v,i)=>v*multiplier[i]),cell=u.d.map((v,i)=>v/multiplier[i]),cells=repeats.reduce((a,b)=>a*b,1),basis=templates[c.parent];
 const counts=Object.fromEntries(families.map(f=>[f,cells*basis[f].length]));
 return {counts,grid:{repeats,cell_A:cell,basis},position(f,i){
  if(!families.includes(f)||!Number.isSafeInteger(i)||i<0||i>=counts[f])throw Error('Invalid interstitial site index.');
  const m=basis[f].length,p=basis[f][i%m],r=Math.floor(i/m),ix=r%repeats[0],iy=Math.floor(r/repeats[0])%repeats[1],iz=Math.floor(r/(repeats[0]*repeats[1]));
  return [ix,iy,iz].map((v,j)=>(v+p[j])*cell[j]);
 }};
}
function allocation(request,total,masses){
 const entries=Object.entries(request??{}).sort(([a],[b])=>a.localeCompare(b));
 if(entries.some(([e,v])=>!Object.hasOwn(masses,e)||typeof v!=='number'||!Number.isFinite(v)||v<0||v>100))throw Error('Interstitial site occupancy must be 0–100% for each element.');
 if(entries.reduce((s,[,v])=>s+v,0)>100+1e-9)throw Error('Each interstitial sublattice must have at most 100% total occupancy.');
 const a=entries.map(([element,v])=>({element,raw:total*v/100,count:Math.floor(total*v/100)}));
 const target=Math.min(total,Math.round(a.reduce((s,r)=>s+r.raw,0)));
 const order=a.slice().sort((x,y)=>(y.raw-y.count)-(x.raw-x.count)||x.element.localeCompare(y.element));
 const left=target-a.reduce((s,r)=>s+r.count,0);
 for(let i=0;i<left;i++)order[i].count++;
 return a.map(({element,count})=>({element,count}));
}
function plan(c,u,masses){
 const sites=describe(c,u),occupancy={},counts={};
 for(const f of families){const request=c.interstitials?.[f]??{};const rows=allocation(request,sites.counts[f],masses);occupancy[f]=rows;counts[f]=rows.reduce((s,r)=>s+r.count,0);}
 return {sites,occupancy,counts,total:counts.oct+counts.tet};
}
function decorate(c,u,atoms,masses){
 const p=plan(c,u,masses),hostCount=atoms.length;
 if(hostCount+p.total>1000000)throw Error('Host plus interstitials exceed one million atoms.');
 const hostSpecies=Object.fromEntries([...new Set(atoms.map(a=>a.element))].sort().map(e=>[e,0]));for(const atom of atoms)hostSpecies[atom.element]++;
 const metadata={schema:'simsforge.crystal-interstitials.v1',geometry:'ideal_parent_sites',grid:p.sites.grid,host_atom_count:hostCount,host_composition:hostSpecies,sublattices:{}};
 for(const [fi,f] of families.entries()){
  const {sites,occupancy}=p;let seed=((c.seed>>>0)^ (fi===0?0x5f356495:0x1b56c4e9))>>>0;
  const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;};
  // Sparse partial Fisher-Yates: no complete list of millions of empty sites.
  const swaps=new Map();let k=0;
  function draw(){const j=k+Math.floor(random()*(sites.counts[f]-k));const value=swaps.get(j)??j;const v=swaps.get(k)??k;if(j!==k)swaps.set(j,v);swaps.delete(k++);return value;}
  const counts={},ranges={},site_indices={};
  for(const {element,count} of occupancy[f]){
   counts[element]=count;
   if(count)ranges[element]=[atoms.length+1,atoms.length+count];
   for(let i=0;i<count;i++){const siteIndex=draw();site_indices[atoms.length+1]=siteIndex;atoms.push({p:sites.position(f,siteIndex),element,site:null,interstitial:f,siteIndex,fixed:false});}
  }
  metadata.sublattices[f]={site_count:sites.counts[f],occupied_count:p.counts[f],vacant_count:sites.counts[f]-p.counts[f],requested_occupancy_percent:{...c.interstitials?.[f]},species_counts:counts,atom_id_ranges:ranges,site_indices};
 }
 return {metadata,sites:p.sites};
}
const api={families,names,describe,plan,decorate,templates};
root.SFCrystalInterstitials=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
