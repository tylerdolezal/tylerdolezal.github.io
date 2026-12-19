/* Arbitrary 5-DOF bicrystal seeds: finite, orthogonal, and nonperiodic. */
(function(root){
'use strict';
const EPS=1e-9, ANGLE_EPS=1e-6;
const limits=Object.freeze({minA:2,maxA:8,minCOverA:1.4,maxCOverA:2,minLengthA:8,maxLengthA:160,
  minOverlap:0.05,maxOverlap:0.95,maxAtoms:100000,maxCandidates:1500000});
const defaults=Object.freeze({parent:'FCC',a:3.52,cOverA:5.18711088516665/3.19599999702099,
  lx:30,ly:30,lz:30,axisPolarDeg:90,axisAzimuthDeg:0,angleDeg:30,
  normalPolarDeg:0,normalAzimuthDeg:0,overlapFraction:0.7});
const defaultsByParent=Object.freeze({
  FCC:defaults,BCC:Object.freeze({...defaults,parent:'BCC',a:2.855324}),
  HCP:Object.freeze({...defaults,parent:'HCP',a:3.19599999702099}),
});
const rad=d=>d*Math.PI/180,deg=r=>r*180/Math.PI;
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const cross=(u,v)=>[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
const norm=v=>Math.hypot(...v), normalize=v=>{const q=norm(v);return v.map(x=>x/q);};
const transpose=M=>[0,1,2].map(i=>M.map(row=>row[i]));
const apply=(M,v)=>M.map(row=>dot(row,v));
const multiply=(A,B)=>A.map(row=>transpose(B).map(col=>dot(row,col)));
const determinant=M=>dot(M[0],cross(M[1],M[2]));
const trace=M=>M[0][0]+M[1][1]+M[2][2];
const snap=x=>Math.abs(x)<1e-15?0:x;
function spherical(polar,azimuth){
  const p=rad(polar),a=rad(azimuth);
  return [Math.sin(p)*Math.cos(a),Math.sin(p)*Math.sin(a),Math.cos(p)].map(snap);
}
function rotation(u,angle){
  const [x,y,z]=u,c=Math.cos(rad(angle)),s=Math.sin(rad(angle)),v=1-c;
  return [[c+x*x*v,x*y*v-z*s,x*z*v+y*s],[y*x*v+z*s,c+y*y*v,y*z*v-x*s],[z*x*v-y*s,z*y*v+x*s,c+z*z*v]].map(r=>r.map(snap));
}
// The rows of aToLab are the lab x,y,z unit vectors expressed in A Cartesian
// coordinates. Prefer the projection of A +x, with +y fallback near parallel.
function frame(normal){
  const ref=Math.abs(normal[0])>0.9?[0,1,0]:[1,0,0];
  const x=normalize(ref.map((v,i)=>v-dot(ref,normal)*normal[i]));
  const y=normalize(cross(normal,x));
  return [x,y,[...normal]];
}
function cubicGroup(){
  const permutations=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
  const sym=[];
  for(const p of permutations)for(const x of [-1,1])for(const y of [-1,1])for(const z of [-1,1]){
    const M=[x,y,z].map((a,i)=>[0,1,2].map(j=>j===p[i]?a:0));
    if(determinant(M)===1) sym.push(M);
  }
  return sym;
}
const symCubic=cubicGroup();
const symHex=Array.from({length:6},(_,i)=>rotation([0,0,1],60*i))
  .concat(Array.from({length:6},(_,i)=>rotation(spherical(90,30*i),180)));
function disorientation(R,parent){
  // A and B have the same point symmetry group: trace(SA R SB) equals
  // trace(R SB SA), so the minimum needs only one group enumeration.
  const cos=Math.max(...(parent==='HCP'?symHex:symCubic).map(S=>(trace(multiply(R,S))-1)/2));
  return cos>=1-1e-14?0:deg(Math.acos(clamp(cos,-1,1)));
}
const lattices={
  FCC:{motif:[[0,0,0],[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0]],n:4,nn:a=>a/Math.sqrt(2)},
  BCC:{motif:[[0,0,0],[0.5,0.5,0.5]],n:2,nn:a=>a*Math.sqrt(3)/2},
  HCP:{motif:[[0,0,0],[2/3,1/3,1/2]],n:2,nn:(a,ca)=>a*Math.min(1,Math.hypot(1/Math.sqrt(3),ca/2))},
};
function parameters(input={}){
  if(!input||typeof input!=='object'||Array.isArray(input)) throw Error('Supply Custom GB settings as an object.');
  const parent=Object.hasOwn(input,'parent')?input.parent:defaults.parent;
  if(typeof parent!=='string'||!Object.hasOwn(lattices,parent)) throw Error('Choose FCC, BCC, or HCP.');
  const o={...defaultsByParent[parent],...input};
  const use=(key,lo,hi,label)=>{
    if(typeof o[key]!=='number'||!Number.isFinite(o[key])||o[key]<lo||o[key]>hi) throw Error(label+' must be '+lo+'–'+hi+'.');
  };
  use('a',limits.minA,limits.maxA,'Lattice parameter a (Å)');
  if(parent==='HCP') use('cOverA',limits.minCOverA,limits.maxCOverA,'HCP c/a');
  for(const axis of ['x','y','z']) use('l'+axis,limits.minLengthA,limits.maxLengthA,axis+' length (Å)');
  use('axisPolarDeg',0,180,'Axis polar angle (degrees)');
  use('axisAzimuthDeg',-360,360,'Axis azimuth (degrees)');
  use('angleDeg',0,180,'Active rotation angle (degrees)');
  use('normalPolarDeg',0,180,'Normal polar angle (degrees)');
  use('normalAzimuthDeg',-360,360,'Normal azimuth (degrees)');
  use('overlapFraction',limits.minOverlap,limits.maxOverlap,'Overlap fraction');
  const axis=spherical(o.axisPolarDeg,o.axisAzimuthDeg);
  const normalA=spherical(o.normalPolarDeg,o.normalAzimuthDeg);
  const bToA=rotation(axis,o.angleDeg),aToLab=frame(normalA);
  const normalB=apply(transpose(bToA),normalA);
  const axisNormalDot=clamp(dot(axis,normalA),-1,1);
  const sin=norm(cross(axis,normalA));
  const axisPlaneAngleDeg=deg(Math.atan2(Math.abs(axisNormalDot),sin));
  const axisNormalAngleDeg=deg(Math.atan2(sin,Math.abs(axisNormalDot)));
  const shortest=disorientation(bToA,parent);
  const relation=o.angleDeg<=ANGLE_EPS?'no-rotation':axisPlaneAngleDeg<=ANGLE_EPS?'tilt':
    axisNormalAngleDeg<=ANGLE_EPS?'twist':'mixed';
  const hi=[o.lx,o.ly,o.lz],center=hi.map(x=>x/2);
  const lattice=lattices[parent];
  const unitVolume=parent==='HCP'?Math.sqrt(3)*o.cOverA*o.a**3/2:o.a**3;
  const estimatedAtomCount=Math.round(lattice.n*hi.reduce((a,b)=>a*b,1)/unitVolume);
  if(estimatedAtomCount>limits.maxAtoms) throw Error('Estimated cell size exceeds '+limits.maxAtoms.toLocaleString('en-US')+' atoms.');
  const bounds={lo:[0,0,0],hi};
  const warnings=[];
  if(shortest<=ANGLE_EPS) warnings.push('The orientations are symmetry-equivalent. This is not an orientation mismatch, though the seed may still have an interface registry fault.');
  else if(shortest<1) warnings.push('The symmetry-reduced misorientation is under 1°. A small free-surface specimen may not resolve the boundary structure.');
  return {o,parent,lattice,axis,normalA,normalB,bToA,aToLab,relation,axisNormalDot,axisPlaneAngleDeg,axisNormalAngleDeg,
    disorientationDeg:shortest,center,estimatedAtomCount,bounds,boundaryPositions:[center[2]],warnings};
}
function description(p){
  return {parent:p.parent,axis:p.axis,normalA:p.normalA,normalB:p.normalB,bToA:p.bToA,aToLab:p.aToLab,
    boundaryCharacter:p.relation,constructedCharacter:p.relation,axisNormalDot:p.axisNormalDot,
    axisNormalAngleDeg:p.axisNormalAngleDeg,axisPlaneAngleDeg:p.axisPlaneAngleDeg,disorientationDeg:p.disorientationDeg,
    bounds:p.bounds,boundaryPositions:p.boundaryPositions,estimatedAtomCount:p.estimatedAtomCount,warnings:p.warnings};
}
function describe(input){return description(parameters(input));}
function latticeMap(o){
  const scale=o.a;
  if(o.parent!=='HCP') return {
    cart:([u,v,w])=>[scale*u,scale*v,scale*w],
    frac:p=>p.map(x=>x/scale),
  };
  const b=scale*Math.sqrt(3)/2,c=scale*o.cOverA;
  return {
    cart:([u,v,w])=>[scale*(u-v/2),b*v,c*w],
    frac:([x,y,z])=>[x/scale+y/(2*b),y/b,z/c],
  };
}
function enumerate(p){
  const {bounds,center,o,lattice,aToLab,bToA}=p;
  const {cart,frac}=latticeMap(o), atoms=[];
  let tested=0;
  const lo=bounds.lo,hi=bounds.hi;
  for(let g=0;g<2;g++){
    const toLab=g?multiply(aToLab,bToA):aToLab;
    const fromLab=transpose(toLab),z0=g?center[2]:lo[2],z1=g?hi[2]:center[2];
    const corners=[];
    for(const x of [lo[0],hi[0]])for(const y of [lo[1],hi[1]])for(const z of [z0,z1]){
      corners.push(frac(apply(fromLab,[x-center[0],y-center[1],z-center[2]])));
    }
    const min=[0,1,2].map(i=>Math.floor(Math.min(...corners.map(c=>c[i]))-1));
    const max=[0,1,2].map(i=>Math.ceil(Math.max(...corners.map(c=>c[i]))));
    tested+=lattice.motif.length*max.reduce((n,v,i)=>n*(v-min[i]+1),1);
    if(tested>limits.maxCandidates) throw Error('Too many sites to enumerate for this orientation; choose a smaller cell.');
    for(let k=min[2];k<=max[2];k++)for(let j=min[1];j<=max[1];j++)for(let i=min[0];i<=max[0];i++){
      for(const basis of lattice.motif){
        const c=apply(toLab,cart([i+basis[0],j+basis[1],k+basis[2]])).map((v,d)=>v+center[d]);
        if(c.some((v,d)=>v<lo[d]-EPS||v>=hi[d]-EPS)) continue;
        if(g===0?c[2]>=center[2]-EPS:c[2]<center[2]-EPS) continue;
        if(atoms.length>=limits.maxAtoms) throw Error('The generated specimen exceeds '+limits.maxAtoms.toLocaleString('en-US')+' atoms.');
        atoms.push({x:c[0]<0?0:c[0],y:c[1]<0?0:c[1],
          z:Math.abs(c[2]-center[2])<EPS?center[2]:Math.max(0,c[2]),grain:g+1});
      }
    }
  }
  return atoms;
}
function scan(atoms,radius,cutoff,prune){
  const buckets=new Map(), kept=[],removedByGrain=[0,0];
  let minSq=Infinity;
  for(const a of atoms){
    const i=Math.floor(a.x/radius),j=Math.floor(a.y/radius),k=Math.floor(a.z/radius);
    let closest=Infinity,clash=false;
    neighbor:for(let dz=-1;dz<=1;dz++)for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){
      const cell=buckets.get([i+dx,j+dy,k+dz].join(','));
      if(!cell) continue;
      for(const b of cell){
        const d2=(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
        if(prune&&a.grain!==b.grain&&d2<cutoff**2*(1-1e-10)){clash=true;break neighbor;}
        if(d2<closest) closest=d2;
      }
    }
    if(clash){removedByGrain[a.grain-1]++;continue;}
    minSq=Math.min(minSq,closest);
    const key=[i,j,k].join(',');
    if(!buckets.has(key)) buckets.set(key,[]);
    buckets.get(key).push(a);
    kept.push(a);
  }
  return {atoms:kept,removedByGrain,minSq};
}
function generate(input){
  const p=parameters(input),o=p.o;
  const all=enumerate(p), initialCount=all.length;
  if(!all.some(a=>a.grain===1)||!all.some(a=>a.grain===2)) throw Error('At least one of the two grains has no sites; use a larger specimen.');
  const nn=p.lattice.nn(o.a,o.cOverA),overlapCutoff=nn*o.overlapFraction;
  const dist=a=>Math.abs(a.z-p.center[2]);
  all.sort((a,b)=>Math.round(dist(b)/EPS)-Math.round(dist(a)/EPS)||a.grain-b.grain||a.z-b.z||a.y-b.y||a.x-b.x);
  const pruned=scan(all,nn*(1+1e-8),overlapCutoff,true);
  const atoms=pruned.atoms;
  if(!atoms.some(a=>a.grain===1)||!atoms.some(a=>a.grain===2)) throw Error('Seam pruning removed an entire grain; use a thicker specimen or smaller overlap cutoff.');
  // Beyond the search radius, the first pass may not have seen the minimum
  // pair in a very small specimen. Re-bin until one candidate is within range.
  let radius=nn*(1+1e-8),minSq=pruned.minSq;
  while(minSq>radius*radius){
    radius*=2;
    minSq=scan(atoms,radius,0,false).minSq;
  }
  const minDistance=Math.sqrt(minSq),removedByGrain=pruned.removedByGrain;
  const overlapRemovals=removedByGrain[0]+removedByGrain[1];
  atoms.sort((a,b)=>a.grain-b.grain||a.z-b.z||a.y-b.y||a.x-b.x);
  const metadata={
    version:'polylab-custom-bicrystal-1',geometry:'bicrystal',parent:p.parent,count:atoms.length,
    pbc:[false,false,false],lattice_parameter:o.a,reference_bounds:p.bounds,units:'angstrom',
    defect_inserted:false,frozen_atom_ids:[],
    ...(p.parent==='HCP'?{c_over_a:o.cOverA,c_lattice_parameter:o.a*o.cOverA}:{}),
    polylab:{
      schema_version:1,preset_id:'custom-5dof',mode:'custom',
      boundary_normal_lab:'z',boundary_positions_A:p.boundaryPositions,boundary_count:1,
      outside_boundaries:'Nonperiodic free surfaces in x, y and z; no periodic counterpart to the central interface.',
      orientation_convention:'Grain A is the reference. B to A is a right-handed active rotation of B crystal basis vectors into A Cartesian coordinates. Lab z is the independent A-frame interface normal.',
      axis_polar_deg:o.axisPolarDeg,axis_azimuth_deg:o.axisAzimuthDeg,rotation_deg:o.angleDeg,
      plane_normal_polar_deg:o.normalPolarDeg,plane_normal_azimuth_deg:o.normalAzimuthDeg,
      rotation_axis_grain_a_cartesian:p.axis,interface_normal_grain_a_cartesian:p.normalA,interface_normal_grain_b_cartesian:p.normalB,
      b_to_a_rotation_matrix:p.bToA,a_to_lab_matrix:p.aToLab,lab_to_a_matrix:transpose(p.aToLab),
      axis_normal_dot:p.axisNormalDot,axis_normal_angle_acute_deg:p.axisNormalAngleDeg,axis_plane_angle_acute_deg:p.axisPlaneAngleDeg,
      boundary_character:p.relation,constructed_axis_plane_relation:p.relation,symmetry_reduced_disorientation_deg:p.disorientationDeg,
      orientation_warnings:p.warnings,grain_boundary_area_A2:o.lx*o.ly,grain_thickness_A:o.lz/2,
      initial_count:initialCount,overlap_removals:overlapRemovals,overlap_removals_by_grain:removedByGrain,
      overlap_cutoff_A:overlapCutoff,min_distinct_atom_distance_A:minDistance,bulk_nearest_neighbor_A:nn,
      overlap_rule:'Nonperiodic cross-grain cutoff; retain sites farther from the nominal plane, with grain A favored on ties.',
      termination:'Two rotated and plane-truncated crystals, no interfacial translation search. Exact plane sites are assigned to grain B.',
      equilibrium_status:'unrelaxed',
    },
  };
  return {...description(p),atoms,metadata,initialCount,overlapRemovals,minDistance,overlapCutoff};
}
const api=Object.freeze({limits,defaults,defaultsByParent,describe,generate});
root.PolyLabCustom=api;
if(typeof module==='object'&&module.exports) module.exports=api;
})(globalThis);
