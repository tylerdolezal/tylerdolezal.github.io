/* Geometry-only void candidates for a specific y-normal polyLab host snapshot. */
(function(root){
'use strict';
const MAX_GRID=500000, MAX_SEEDS=24000, EPS=1e-9;
const axis=['x','y','z'];
const directions=[];
for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x||y||z)directions.push([x,y,z]);
const clamp=(v,a,b)=>Math.min(b,Math.max(a,v));
const wrap=(v,n)=>((v%n)+n)%n;
const distance=(a,b,L,pbc)=>a.reduce((s,q,i)=>{let d=q-b[i];if(pbc[i])d-=L[i]*Math.round(d/L[i]);return s+d*d;},0);
function references(parent,a,ca){
 if(parent==='FCC')return [{name:'octahedral',radius_A:a/2,coordination:6},{name:'tetrahedral',radius_A:a*Math.sqrt(3)/4,coordination:4}];
 if(parent==='BCC')return [{name:'tetrahedral',radius_A:a*Math.sqrt(5)/4,coordination:4},{name:'octahedral (not a clearance maximum)',radius_A:a/2,coordination:2}];
 if(parent==='HCP'&&Number.isFinite(ca)&&ca>0)return [{name:'octahedral',radius_A:a*Math.sqrt(1/3+ca*ca/16),coordination:6},{name:'tetrahedral',radius_A:a*(ca/4+1/(3*ca)),coordination:4}];
 throw Error('Expected a supported parent lattice and valid reference parameters.');
}
function boundaryRoles(model){
 const lo=model?.bounds?.lo?.[1],hi=model?.bounds?.hi?.[1],planes=model?.boundaryPositions;
 if(model?.metadata?.polylab?.boundary_normal_lab!=='y'||!Number.isFinite(lo)||!Number.isFinite(hi)||
    hi<=lo||!Array.isArray(planes))return [];
 const near=(a,b)=>Number.isFinite(a)&&Math.abs(a-b)<=1e-9*Math.max(1,hi-lo),middle=lo+(hi-lo)/2;
 if(model.metadata.pbc?.[1]&&planes.length===2&&near(planes[0],lo)&&near(planes[1],middle))
  return ['periodic-seam','central'];
 if(!model.metadata.pbc?.[1]&&planes.length===1&&near(planes[0],middle))return ['central'];
 return [];
}
function supportsIgnorePbcGb(model){return boundaryRoles(model)[0]==='periodic-seam';}
function scan(model,options={}){
 const md=model?.metadata,pbc=md?.pbc,lo=model?.bounds?.lo,hi=model?.bounds?.hi;
 const a=md?.lattice_parameter;
 if(md?.polylab?.boundary_normal_lab!=='y'||!Array.isArray(model.atoms)||!model.atoms.length||
  !lo||!hi||!Array.isArray(pbc)||pbc.length!==3||!Number.isFinite(a)||a<=0)throw Error('Generate a y-normal polyLab bicrystal first.');
 const L=hi.map((q,i)=>q-lo[i]),planes=model.boundaryPositions.map(v=>v-lo[1]);
 const halfWidth=options.halfWidth??a,spacing=options.spacing??0.16*a;
 const merge=options.merge??0.22*a,minRadius=options.minRadius??0.29*a;
 const roles=boundaryRoles(model), central=roles.indexOf('central');
 const ignore=options.ignorePbcGb===true;
 if(ignore&&!supportsIgnorePbcGb(model))throw Error('Ignore PBC GB is only available for a y-periodic bicrystal with a central boundary and a periodic seam.');
 const surface=options.surfaceMargin??1.25*a, controls=!ignore&&(options.bulk??true);
 if(![halfWidth,spacing,merge,minRadius,surface].every(Number.isFinite)||halfWidth<=0||
    spacing<0.07*a||spacing>0.35*a||merge<=0||minRadius<=0||minRadius>=0.9*a||surface<0.9*a)
   throw Error('Use positive search settings, grid spacing 0.07–0.35 × a, and a free-surface guard ≥ 0.9 × a.');
 const bulkRefs=references(md.parent,a,md.c_over_a), local=(r)=>r.map((q,i)=>pbc[i]?wrap(q,L[i]):q);
 const n=L.map(q=>Math.max(1,Math.floor(q/(0.65*a)))),pitch=L.map((q,i)=>q/n[i]);
 const idx=(i,j,k)=>((i*n[1])+j)*n[2]+k;
 const buckets=Array.from({length:n.reduce((u,v)=>u*v,1)},()=>[]);
 const atoms=model.atoms.map((p,i)=>({id:p.id??i+1,g:p.grain,r:axis.map((k,j)=>p[k]-lo[j])}));
 const amin=[Infinity,Infinity,Infinity],amax=[-Infinity,-Infinity,-Infinity];
 for(const p of atoms){
   const cell=p.r.map((v,i)=>{amin[i]=Math.min(amin[i],v);amax[i]=Math.max(amax[i],v);return clamp(Math.floor(v/pitch[i]),0,n[i]-1);});
   buckets[idx(...cell)].push(p);
 }
 const cutoff=0.95*a, cutoff2=cutoff*cutoff;
 function nearby(p,r,visit){
   const mn=p.map((q,i)=>Math.floor((q-r)/pitch[i])),mx=p.map((q,i)=>Math.floor((q+r)/pitch[i]));
   for(let i=mn[0];i<=Math.min(mx[0],pbc[0]?mn[0]+n[0]-1:n[0]-1);i++){
    if(i<0&&!pbc[0])continue;const u=pbc[0]?wrap(i,n[0]):i;
    for(let j=mn[1];j<=Math.min(mx[1],pbc[1]?mn[1]+n[1]-1:n[1]-1);j++){
     if(j<0&&!pbc[1])continue;const v=pbc[1]?wrap(j,n[1]):j;
     for(let k=mn[2];k<=Math.min(mx[2],pbc[2]?mn[2]+n[2]-1:n[2]-1);k++){
      if(k<0&&!pbc[2])continue;const w=pbc[2]?wrap(k,n[2]):k;
      for(const atom of buckets[idx(u,v,w)])visit(atom);
     }
    }
   }
 }
 function clearance2(p){
   let best=cutoff2;
   const consider=(atom)=>{
    let sum=0;
    for(let i=0;i<3;i++){let d=p[i]-atom.r[i];if(pbc[i])d-=L[i]*Math.round(d/L[i]);sum+=d*d;}
    if(sum<best)best=sum;
   };
   nearby(p,cutoff,consider);
   if(best<cutoff2-EPS)return best;
   const outer=1.8*a;best=outer*outer;nearby(p,outer,consider);
   return best>=outer*outer-EPS?NaN:best;
 }
 function nearestPlane(y){
  let d=Infinity,index=-1;
  for(let i=0;i<planes.length;i++){
   let delta=y-planes[i];if(pbc[1])delta-=L[1]*Math.round(delta/L[1]);
   if(Math.abs(delta)<d){index=i;d=Math.abs(delta);}
  }
  return {index,d};
 }
 const within=(p,guard)=>p.every((v,i)=>pbc[i]||(v>=amin[i]+guard&&v<=amax[i]-guard));
 const from=L.map((_,i)=>pbc[i]?0:amin[i]+surface-2*spacing);
 const to=L.map((q,i)=>pbc[i]?q:amax[i]-surface+2*spacing);
 if(from.some((v,i)=>to[i]<=v+spacing))throw Error('The specimen is too small to keep the search away from its free surfaces. Enlarge it.');
 const counts=L.map((_,i)=>Math.max(3,Math.ceil((to[i]-from[i])/spacing)));
 const [nx,ny,nz]=counts;
 const step=counts.map((q,i)=>(to[i]-from[i])/q);
 const total=nx*ny*nz;
 if(total>4*MAX_GRID)throw Error('The cell/grid combination is too large. Increase spacing or use a smaller cell.');
 // Keep padding around the central search slab for the peak and refinement
 // stencils. Clearance must still see the full periodic host on every axis.
 const active=Array.from({length:ny},(_,j)=>{
  const y=from[1]+(j+0.5)*step[1];
  return controls||(ignore?Math.abs(y-planes[central]):nearestPlane(y).d)<=halfWidth+4*spacing;
 });
 const evaluated=nx*nz*active.filter(Boolean).length;
 if(evaluated>MAX_GRID)throw Error('Search exceeds 500,000 samples. Increase grid spacing, turn off grain-interior candidates, or use a smaller cell.');
 const field=new Float64Array(total);field.fill(NaN);
 const at=(i,j,k)=>(i*ny+j)*nz+k;
 const location=(i,j,k)=>[i,j,k].map((q,d)=>from[d]+(q+0.5)*step[d]);
 for(let j=0;j<ny;j++){
   if(!active[j])continue;
   for(let i=0;i<nx;i++)for(let k=0;k<nz;k++)field[at(i,j,k)]=clearance2(location(i,j,k));
 }
 const seeds=[];
 for(let i=0;i<nx;i++)for(let j=0;j<ny;j++)for(let k=0;k<nz;k++){
   const v=field[at(i,j,k)];if(!Number.isFinite(v)||v<0.75*minRadius*minRadius)continue;
   const p=location(i,j,k);if(!within(p,surface-spacing))continue;
   let peak=true;
   for(const d of directions){
     const q=[i+d[0],j+d[1],k+d[2]].map((val,h)=>pbc[h]?wrap(val,counts[h]):val);
     if(q.some((val,h)=>val<0||val>=counts[h])){peak=false;break;}
     const w=field[at(...q)];if(!Number.isFinite(w)||w>v+EPS){peak=false;break;}
   }
   if(peak){seeds.push(p);if(seeds.length>MAX_SEEDS)throw Error('Too many void seeds for the preview. Restrict the search or increase spacing.');}
 }
 const localLimit=Math.max(...step);
 const refined=[];
 for(const seed of seeds){
   let p=seed,v=clearance2(p);
   for(let h=localLimit/2;h>=0.002*a;h/=2){
     for(let iter=0;iter<10;iter++){
       let best=v,target=null;
       for(const u of directions){
         const q=local(p.map((x,i)=>x+h*u[i]));
         if(!within(q,surface-spacing)||distance(q,seed,L,pbc)>(1.75*localLimit)**2)continue;
         const r=clearance2(q);
         if(r>best+EPS){best=r;target=q;}
       }
       if(!target)break;p=target;v=best;
     }
   }
   if(!within(p,surface)||v<minRadius*minRadius)continue;
   // Reject obvious saddles / truncated climbs at the final point.
   if(directions.some(u=>clearance2(local(p.map((q,i)=>q+0.012*a*u[i])))>v+(0.006*a)**2))continue;
   const plane=nearestPlane(p[1]);
   if(ignore&&plane.index!==central)continue;
   const region=plane.d<=halfWidth?'grain-boundary':controls&&plane.d>=halfWidth+0.35*a?'grain-interior':null;
   if(!region)continue;
   refined.push({p,region,r:Math.sqrt(v),plane});
 }
 // Deterministic ordering makes manifest IDs stable under an identical scan and geometry.
 refined.sort((u,v)=>v.r-u.r||u.p[1]-v.p[1]||u.p[0]-v.p[0]||u.p[2]-v.p[2]);
 const siteBins=new Map(),nb=L.map(l=>Math.max(1,Math.floor(l/merge))),sp=L.map((l,i)=>l/nb[i]);
 const gridOf=p=>p.map((v,i)=>clamp(Math.floor(v/sp[i]),0,nb[i]-1));
 const unique=[];
 for(const q of refined){
  const g=gridOf(q.p);
  const keys=[g,...directions.map(d=>g.map((x,i)=>x+d[i]))].map(u=>u.map((x,i)=>pbc[i]?wrap(x,nb[i]):x).join(','));
  if(keys.some(k=>siteBins.get(k)?.some(v=>distance(v.p,q.p,L,pbc)<merge**2)))continue;
  const key=g.join(',');if(!siteBins.has(key))siteBins.set(key,[]);siteBins.get(key).push(q);unique.push(q);
 }
 const sites=unique.map((q,i)=>{
   const shellLimit=q.r+0.035*a, nearest=[];
   nearby(q.p,shellLimit,(atom)=>{const d=Math.sqrt(distance(q.p,atom.r,L,pbc));if(d<=shellLimit)nearest.push({id:atom.id,grain:atom.g,distance_A:d});});
   nearest.sort((x,y)=>x.distance_A-y.distance_A||x.id-y.id);
   const match=bulkRefs.find(ref=>!ref.name.includes('not a')&&Math.abs(q.r-ref.radius_A)<=0.025*a&&ref.coordination===nearest.length);
   return {id:`I${String(i+1).padStart(5,'0')}`,position_A:q.p.map((x,j)=>x+lo[j]),region:q.region,
    distance_to_nominal_boundary_A:q.plane.d,nominal_boundary_index:q.plane.index,
    clearance_A:q.r,local_shell_count:nearest.length,neighbor_grains:[...new Set(nearest.map(n=>n.grain))].sort(),
    bulk_geometry_match:match?.name??null,occupancy:null};
 });
 const input=md.polylab;
 const state=moves({sites,host_id_max:atoms.reduce((m,p)=>Math.max(m,p.id),0)});
 return {schema:'simsforge.interstitial-sites.v1',frame:'gb-normal-y-depth-z',geometry_source:model.source??(md.polylab.starting_geometry?.kind==='benchmark-derived'?'benchmark-derived-polylab-starter':'unrelaxed-polylab-seed'),
   preset_id:input.preset_id,parent:md.parent,element:model.hostElement??null,host_geometry:input,
   host_atom_count:atoms.length,host_id_max:atoms.reduce((m,p)=>Math.max(m,p.id),0),bounds:{lo:[...lo],hi:[...hi]},pbc:[...pbc],
   nominal_boundary_y_A:[...model.boundaryPositions],...(roles.length?{nominal_boundary_roles:roles}:{}),
   lattice_parameter_A:a,c_over_a:md.c_over_a??null,
   method:'Grid-seeded maxima of nearest-host-atom distance with PBC and free-surface guard; geometry only.',
   search:{half_width_A:halfWidth,requested_grid_spacing_A:spacing,actual_grid_spacing_A:step,merge_distance_A:merge,
    min_clearance_A:minRadius,free_surface_guard_A:surface,include_grain_interior:controls,
    ignore_pbc_gb:ignore,excluded_periodic_boundary_indices:ignore?[roles.indexOf('periodic-seam')]:[],grid_points:evaluated},
   host_reference:atoms.map(({id,r})=>[id,...r.map((v,i)=>v+lo[i])]),
   bulk_references:bulkRefs,sites,...state,
   occupancy_convention:'No interstitials are present in this host-only scan. Track actual interstitial atom IDs separately before proposing deletions.'};
}
function moves(manifest,occupancies={}){
 const ids=new Set(manifest.sites.map(s=>s.id)),atoms=new Set();
 if(!Number.isSafeInteger(manifest.host_id_max)||manifest.host_id_max<1)throw Error('A valid host ID bound is required.');
 for(const [id,o] of Object.entries(occupancies)){
  if(!ids.has(id)||!o||!Number.isSafeInteger(o.atom_id)||o.atom_id<1||
    o.atom_id<=manifest.host_id_max||
    typeof o.species!=='string'||!/^[A-Z][a-z]?$/.test(o.species)||atoms.has(o.atom_id)){
      throw Error('Deletion requires a unique, explicitly tracked interstitial atom ID and species at a known site, not a host atom.');
  }
  atoms.add(o.atom_id);
 }
 return {insertion_site_ids:manifest.sites.filter(s=>!Object.hasOwn(occupancies,s.id)).map(s=>s.id),
  deletion_sites:Object.entries(occupancies).map(([site_id,o])=>({site_id,atom_id:o.atom_id,species:o.species}))};
}
function readDump(base,text,name='LAMMPS dump'){
 if(typeof text!=='string'||text.length>20*1024*1024)throw Error('Use one host-only dump frame under 20 MiB.');
 const lines=text.trim().split(/\r?\n/),take=(i)=>lines[i]?.trim()??'';
 if(take(0)!=='ITEM: TIMESTEP'||take(2)!=='ITEM: NUMBER OF ATOMS')throw Error('Expected one LAMMPS custom dump frame.');
 const frame=Number(take(1)),n=Number(take(3));
 if(!Number.isSafeInteger(frame)||n!==base.atoms.length||lines.length!==n+9)
    throw Error('Expected a single frame with the same number of host atoms as the current bicrystal.');
 const box=take(4).split(/\s+/);
 if(box.length!==6||box.slice(0,3).join(' ')!=='ITEM: BOX BOUNDS'||box.slice(3).some((b,i)=>base.metadata.pbc[i]?b!=='pp':!(/^[fsm]{2}$/.test(b))))
   throw Error('Expected an orthogonal box with the same periodic flags as the current bicrystal.');
 const bounds={lo:[],hi:[]};
 for(let i=0;i<3;i++){
  const q=take(i+5).split(/\s+/).map(Number);
  if(q.length!==2||!q.every(Number.isFinite)||q[1]<=q[0])throw Error('Invalid orthogonal dump bounds.');
  const original=base.bounds.hi[i]-base.bounds.lo[i], span=q[1]-q[0];
  if(span<0.65*original||span>1.35*original)throw Error('The box spans differ too much from the current bicrystal. Use its matching y-normal, single-frame dump.');
  bounds.lo.push(q[0]);bounds.hi.push(q[1]);
 }
 const columns=take(8).split(/\s+/);
 if(columns.slice(0,2).join(' ')!=='ITEM: ATOMS')throw Error('Expected LAMMPS ITEM: ATOMS columns.');
 const needed=['id','type','x','y','z'].map(k=>columns.slice(2).indexOf(k));
 if(needed.some(i=>i<0))throw Error('Include id type x y z (unscaled coordinates) in the dump.');
 const ordered=base.atoms.filter(p=>p.grain===1).concat(base.atoms.filter(p=>p.grain===2)), atoms=new Array(n);
 for(let i=9;i<lines.length;i++){
  const values=take(i).split(/\s+/),[id,type,...r]=needed.map(j=>Number(values[j]));
  if(!Number.isSafeInteger(id)||id<1||id>n||atoms[id-1]||type!==1||!r.every(Number.isFinite))
     throw Error('Expected unique original host IDs and type 1 only; do not use an interstitial-loaded structure.');
  const p=r.map((v,d)=>{
   const l=bounds.lo[d],h=bounds.hi[d];
   if(base.metadata.pbc[d])return l+wrap(v-l,h-l);
   if(v<l-1e-6||v>h+1e-6)throw Error('A free-surface host atom lies outside its dump bounds.');
   return clamp(v,l,h);
  });
  atoms[id-1]={id,grain:ordered[id-1].grain,x:p[0],y:p[1],z:p[2]};
 }
 const boundaryPositions=base.boundaryPositions.map(y=>bounds.lo[1]+(y-base.bounds.lo[1])/
  (base.bounds.hi[1]-base.bounds.lo[1])*(bounds.hi[1]-bounds.lo[1]));
 return {...base,atoms,bounds,boundaryPositions,source:{kind:'user-supplied-host-dump',name:String(name).slice(0,220),timestep:frame,
   nominal_plane_rule:'Original nominal fractional y positions remapped to the dump box; verify migrated interfaces and adjust the search width.'}};
}
const api=Object.freeze({scan,references,moves,readDump,boundaryRoles,supportsIgnorePbcGb});
root.PolyLabInterstitial=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
