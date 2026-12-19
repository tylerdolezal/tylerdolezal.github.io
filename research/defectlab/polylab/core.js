/* Exact commensurate FCC, BCC, and HCP orientation geometry; not a grain boundary relaxation. */
(function(root){
'use strict';
const EPS=1e-10, MAX_ATOMS=100000, MAX_REPEATS=16, MIN_A=2, MAX_A=8, MIN_CA=1.4, MAX_CA=2;
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const norm=v=>Math.hypot(...v);
const limits=Object.freeze({minA:MIN_A,maxA:MAX_A,maxRepeats:MAX_REPEATS,maxAtoms:MAX_ATOMS,minCOverA:MIN_CA,maxCOverA:MAX_CA});
const defaults=Object.freeze({presetId:'sigma3-111',a:3.52,nx:4,ny:3,nz:3});
const mgA=3.19599999702099, mgC=5.18711088516665;
const defaultsByParent=Object.freeze({FCC:defaults,BCC:Object.freeze({...defaults,presetId:'bcc-sigma3-112',a:2.855324}),
  HCP:Object.freeze({presetId:'hcp-sigma7-1230',a:mgA,cOverA:mgC/mgA,nx:2,ny:2,nz:6})});
const bccReference='https://www.sciencedirect.com/science/article/am/pii/S0927025616302233?via%3Dihub=#page=6';
const tilt=(h,k,id,parent='FCC')=>({
  id,parent,title:'Σ5 [001]('+h+k+'0) symmetric tilt',sigma:5,
  plane:[h,k,0],axis:[0,0,1],axisLab:'x',angleDeg:2*Math.atan2(k,h)*180/Math.PI,
  disorientationDeg:Math.min(2*Math.atan2(k,h),Math.PI/2-2*Math.atan2(k,h))*180/Math.PI,
  description:'A symmetric [001] tilt with a ('+h+k+'0) boundary plane in grain 1. The angle uses the boundary-plane convention.',
  axes:[[[0,0,1],[k,-h,0],[h,k,0]],[[0,0,1],[-k,-h,0],[h,-k,0]]],
  reference:parent==='BCC'?bccReference:'https://www.nature.com/articles/ncomms2919',
});
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function reduced(v){
  const d=v.reduce((a,b)=>gcd(a,b),0);
  return v.map(x=>x/d||0);
}
const hexDot=(a,b)=>a[0]*b[0]+a[1]*b[1]-(a[0]*b[1]+a[1]*b[0])/2+a[2]*b[2];
function hexAxes(h,k,twist){
  const line=reduced([k,-h,0]);
  const normal=reduced([2*h+k,h+2*k,0]);
  const c=[0,0,1];
  return twist?[line,normal,c]:[c,line,normal];
}
const mgSeeds={
  'hcp-sigma7-1230':[0,0.25,0.91],
  'hcp-sigma13-0001':[0.375,0.125,0.55],
  'hcp-sigma13-2570':[0.25,0.375,0.91],
};
function hexPreset(h,k,sigma,id,twist=false){
  const axes=[hexAxes(h,k,twist),hexAxes(k,h,twist)];
  const n=twist?1:2;
  const [a,b]=axes.map(v=>v[n]);
  const angleDeg=Math.acos(hexDot(a,b)/Math.sqrt(hexDot(a,a)*hexDot(b,b)))*180/Math.PI;
  return {
    id,parent:'HCP',sigma,angleDeg,disorientationDeg:angleDeg,axes,
    defaultShiftXFraction:mgSeeds[id][0],defaultShiftYFraction:mgSeeds[id][1],defaultOverlapFraction:mgSeeds[id][2],
    kind:twist?'twist':'tilt',axis:[0,0,0,1],axisLab:twist?'z':'x',cAxis:twist?2:0,
    plane:twist?[0,0,0,1]:[h,k,-h-k,0],
    plane2:twist?[0,0,0,1]:[k,h,-h-k,0],
    title:twist?'Σ13 (0001) basal twist':'Σ'+sigma+' ('+h+' '+k+' '+(-h-k)+' 0) symmetric tilt',
    description:twist?'Basal [0001] twist boundary in an exact rectangular coincidence supercell.':
      'Prismatic symmetric tilt boundary with [0001] lying in the interface.',
    reference:twist?'https://doi.org/10.1016/j.matlet.2014.08.152':'https://doi.org/10.1007/s40195-025-01935-w',
  };
}
const presets=[
  {id:'sigma3-111',parent:'FCC',title:'Σ3 {111} coherent twin',sigma:3,plane:[1,1,1],axis:[1,1,1],axisLab:'z',
   angleDeg:60,disorientationDeg:60,
   description:'A 60° ⟨111⟩ twin with coherent {111} mirror stacking at both interfaces.',
   axes:[[[1,-1,0],[1,1,-2],[1,1,1]],[[0,-1,1],[2,-1,-1],[1,1,1]]]},
  tilt(2,1,'sigma5-210'),tilt(3,1,'sigma5-310'),
  {id:'bcc-sigma3-112',parent:'BCC',title:'Σ3 {112} twin',sigma:3,plane:[1,1,2],defaultShiftYFraction:0.16,
   axis:[1,-1,0],axisLab:'x',angleDeg:Math.acos(1/3)*180/Math.PI,disorientationDeg:60,
   description:'BCC {112} twin crystallography with an in-plane registry offset chosen for the Fe seed. The 70.53° construction and 60° cubic disorientation are symmetry-equivalent.',
   axes:[[[1,-1,0],[1,1,-1],[1,1,2]],[[1,-1,0],[1,1,1],[-1,-1,2]]],reference:bccReference},
  tilt(2,1,'bcc-sigma5-210','BCC'),tilt(3,1,'bcc-sigma5-310','BCC'),
  hexPreset(1,2,7,'hcp-sigma7-1230'),
  hexPreset(2,5,13,'hcp-sigma13-0001',true),
  hexPreset(2,5,13,'hcp-sigma13-2570'),
];
const deepFreeze=v=>{
  if(v&&typeof v==='object'&&!Object.isFrozen(v)){Object.values(v).forEach(deepFreeze);Object.freeze(v);}
  return v;
};
const catalog=deepFreeze(presets.map(({axes,...p})=>p));
function fccInteger(v){return v.every(Number.isInteger)&&v.reduce((s,x)=>s+x,0)%2===0;}
function bccInteger(v){
  return v.every(Number.isInteger)&&v.every(x=>(x-v[0])%2===0);
}
const lattices={
  FCC:{isSite:fccInteger,sitesPerCube:4,nearest:a=>a/Math.sqrt(2)},
  BCC:{isSite:bccInteger,sitesPerCube:2,nearest:a=>a*Math.sqrt(3)/2},
  HCP:{nearest:(a,cOverA)=>a*Math.min(1,Math.hypot(1/Math.sqrt(3),cOverA/2))},
};
function baseAxes(axes,isSite){
  return axes.map(v=>v.map(x=>x*(isSite(v)?0.5:1)));
}
// Double Cartesian lattice coordinates to avoid floating-point parity checks.
// FCC indices sum to an even integer; BCC indices share the same parity.
function makeCell(axes,lattice){
  const translations=baseAxes(axes,lattice.isSite);
  const search=[0,1,2].map(i=>{
    const vs=translations.map(v=>v[i]*2);
    return [vs.reduce((s,v)=>s+Math.min(0,v),0),vs.reduce((s,v)=>s+Math.max(0,v),0)];
  });
  const points=[];
  for(let x=search[0][0];x<=search[0][1];x++)
    for(let y=search[1][0];y<=search[1][1];y++)
      for(let z=search[2][0];z<=search[2][1];z++){
        const p=[x,y,z]; if(!lattice.isSite(p)) continue;
        const f=translations.map(v=>dot(p,v)/(2*dot(v,v)));
        if(f.every(q=>q>=-EPS&&q<1-EPS)) points.push(f.map(q=>Math.abs(q)<EPS?0:q));
      }
  const lengths=translations.map(norm);
  if(points.length!==Math.round(lattice.sitesPerCube*lengths.reduce((x,y)=>x*y,1))) throw Error('Crystal cell count inconsistency.');
  points.sort((a,b)=>a[2]-b[2]||a[1]-b[1]||a[0]-b[0]);
  return {lengths,points};
}
// Crystal coordinates use the 120° a1,a2 basis and independent c. An HCP
// translation repeat is orthogonal in the physical metric, not its index
// coordinates. The 2-site basis alternates A and B basal layers at c/2.
function makeHexCell(translations){
  const search=[0,1,2].map(i=>{
    const v=translations.map(t=>t[i]);
    return [v.reduce((s,x)=>s+Math.min(0,x),0)-1,v.reduce((s,x)=>s+Math.max(0,x),0)];
  });
  const lengths=translations.map(v=>Math.sqrt(hexDot(v,v)));
  const determinant=dot(translations[0],[
    translations[1][1]*translations[2][2]-translations[1][2]*translations[2][1],
    translations[1][2]*translations[2][0]-translations[1][0]*translations[2][2],
    translations[1][0]*translations[2][1]-translations[1][1]*translations[2][0],
  ]);
  if(determinant<=0 || translations.some((v,i)=>translations.some((w,j)=>i!==j&&hexDot(v,w)!==0))){
    throw Error('HCP repeat is not right-handed and orthogonal.');
  }
  const points=[];
  const motif=[[0,0,0],[2/3,1/3,1/2]];
  for(let x=search[0][0];x<=search[0][1];x++)
    for(let y=search[1][0];y<=search[1][1];y++)
      for(let z=search[2][0];z<=search[2][1];z++){
        for(const q of motif){
          const p=[x+q[0],y+q[1],z+q[2]];
          const f=translations.map(t=>hexDot(p,t)/hexDot(t,t));
          if(f.every(u=>u>=-EPS&&u<1-EPS)) points.push(f.map(u=>Math.abs(u)<EPS?0:u));
        }
      }
  if(points.length!==2*determinant) throw Error('HCP cell count inconsistency.');
  points.sort((a,b)=>a[2]-b[2]||a[1]-b[1]||a[0]-b[0]);
  return {lengths,points};
}
const hex4=([u,v,w])=>reduced([2*u-v,2*v-u,-u-v,3*w]);
function hexCartesian([u,v,w],cOverA){return [u-v/2,Math.sqrt(3)*v/2,w*cOverA];}
const definitions=presets.map(p=>{
  const lattice=lattices[p.parent];
  const cells=p.axes.map(axes=>p.parent==='HCP'?makeHexCell(axes):makeCell(axes,lattice));
  if(cells[0].points.length!==cells[1].points.length ||
     cells[0].lengths.some((v,i)=>Math.abs(v-cells[1].lengths[i])>EPS)){
    throw Error('Incommensurate preset.');
  }
  return {...p,cells,lattice};
});
function parameters(input={}){
  if(!input || typeof input!=='object' || Array.isArray(input)) throw Error('Choose a bicrystal preset and cell settings.');
  const selection=Object.hasOwn(input,'presetId')?input.presetId:defaults.presetId;
  const definition=definitions.find(p=>p.id===selection);
  if(!definition) throw Error('Unknown bicrystal preset.');
  const o={...defaultsByParent[definition.parent],...input};
  if(definition.parent!=='FCC'){
    for(const name of ['shiftXFraction','shiftYFraction']){
      o[name]=Object.hasOwn(input,name)?input[name]:(name==='shiftYFraction'?definition.defaultShiftYFraction??0:definition.defaultShiftXFraction??0);
      if(typeof o[name]!=='number'||!Number.isFinite(o[name])||o[name]<-1||o[name]>1){
        throw Error('Rigid shift fractions must be numbers between −1 and 1.');
      }
    }
    o.overlapFraction=Object.hasOwn(input,'overlapFraction')?input.overlapFraction:(definition.defaultOverlapFraction??0.7);
    if(typeof o.overlapFraction!=='number'||!Number.isFinite(o.overlapFraction)||o.overlapFraction<0.05||o.overlapFraction>0.95){
      throw Error('Overlap fraction must be 0.05–0.95 times the bulk nearest-neighbor distance.');
    }
  }else{
    o.shiftXFraction=0;o.shiftYFraction=0;o.overlapFraction=0.7;
  }
  if(definition.parent==='HCP'){
    if(typeof o.cOverA!=='number'||!Number.isFinite(o.cOverA)||o.cOverA<MIN_CA||o.cOverA>MAX_CA){
      throw Error('HCP c/a must be '+MIN_CA+'–'+MAX_CA+'.');
    }
    for(const name of ['phaseNormal1','phaseNormal2']){
      if(Object.hasOwn(input,name)&&(typeof o[name]!=='number'||!Number.isFinite(o[name])||o[name]<0||o[name]>=1)){
        throw Error('Normal phases must be fractions from 0 (inclusive) to 1 (exclusive).');
      }
    }
  }
  if(typeof o.a!=='number'||!Number.isFinite(o.a)||o.a<MIN_A||o.a>MAX_A){
    throw Error('Lattice parameter must be '+MIN_A+'–'+MAX_A+' Å.');
  }
  const repeats=[o.nx,o.ny,o.nz];
  if(!repeats.every(n=>Number.isInteger(n)&&n>=1&&n<=MAX_REPEATS)){
    throw Error('Cell repeats must be integers from 1 through '+MAX_REPEATS+'.');
  }
  const initialCount=2*definition.cells[0].points.length*repeats.reduce((a,b)=>a*b,1);
  if(initialCount>MAX_ATOMS) throw Error('Choose fewer repeats: the cell exceeds '+MAX_ATOMS.toLocaleString('en-US')+' initial atoms.');
  const hi=definition.cells[0].lengths.map((v,i)=>v*o.a*repeats[i]*(i===2?2:1)*(definition.cAxis===i?o.cOverA:1));
  const bounds={lo:[0,0,0],hi};
  return {o,definition,repeats,initialCount,bounds,boundaryPositions:[0,hi[2]/2]};
}
function estimate(input){
  const {initialCount,bounds,boundaryPositions}=parameters(input);
  return {initialCount,bounds,boundaryPositions};
}
const mod=(i,n)=>(i%n+n)%n;
function wrapUnit(n){const t=mod(n,1);return t<EPS||t>1-EPS?0:t;}
function normalPhase(cell,coherent){
  if(coherent) return 0;
  // For the tilt boundaries put each surface midway between ideal atomic
  // layers. This is a deterministic translation state, not an optimized one.
  const first=cell.points.find(p=>p[2]>EPS)?.[2]??1;
  return first/2;
}
function dSquare(a,b,lengths){
  const dv=[a.x-b.x,a.y-b.y,a.z-b.z];
  return dv.reduce((s,x,i)=>{
    const d=x-lengths[i]*Math.round(x/lengths[i]); return s+d*d;
  },0);
}
function clean(atoms,lengths,nearestNeighbor,cutoff){
  const searchRadius=nearestNeighbor*(1+1e-8);
  const parts=lengths.map(L=>Math.max(1,Math.floor(L/searchRadius)));
  const buckets=Array.from({length:parts.reduce((a,b)=>a*b,1)},()=>null);
  const bin=(i,j,k)=>i+parts[0]*(j+parts[1]*k);
  const coords=a=>[a.x,a.y,a.z].map((v,i)=>Math.min(parts[i]-1,Math.floor(parts[i]*v/lengths[i])));
  const seen=new Int32Array(buckets.length);
  let ticket=0,minSq=Infinity;
  const removedByGrain=[0,0], atomsOut=[];
  for(const a of atoms){
    const [x,y,z]=coords(a);
    ticket++;
    let closest=Infinity, clash=false;
    neighbors:for(let k=-1;k<=1;k++)for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
      const id=bin(mod(x+i,parts[0]),mod(y+j,parts[1]),mod(z+k,parts[2]));
      if(seen[id]===ticket) continue;
      seen[id]=ticket;
      for(const b of buckets[id]||[]){
        const d2=dSquare(a,b,lengths);
        if(d2<cutoff*cutoff*(1-1e-10)){
          if(a.grain===b.grain) throw Error('Unexpected overlap inside one grain.');
          clash=true; break neighbors;
        }
        if(d2<closest) closest=d2;
      }
    }
    if(clash){removedByGrain[a.grain-1]++;continue;}
    if(closest<minSq) minSq=closest;
    const id=bin(x,y,z); (buckets[id]??=[]).push(a); atomsOut.push(a);
  }
  if(!(Number.isFinite(minSq)&&minSq<=searchRadius*searchRadius)) throw Error('Could not verify a bulk nearest-neighbor pair.');
  return {atoms:atomsOut,removedByGrain,minDistance:Math.sqrt(minSq)};
}
function generate(input){
  const {o,definition,repeats,initialCount,bounds,boundaryPositions}=parameters(input);
  const half=bounds.hi[2]/2;
  const twin=definition.sigma===3;
  const coherent=twin&&!o.shiftXFraction&&!o.shiftYFraction&&o.overlapFraction===0.7;
  const hcp=definition.parent==='HCP';
  const phases=definition.cells.map((c,g)=>hcp?(o['phaseNormal'+(g+1)]??normalPhase(c,twin)):normalPhase(c,twin));
  const pitch=bounds.hi.map((v,i)=>v/repeats[i]/(i===2?2:1));
  const all=[];
  for(let g=0;g<2;g++){
    for(let k=0;k<o.nz;k++)for(let j=0;j<o.ny;j++)for(let i=0;i<o.nx;i++){
      for(const p of definition.cells[g].points){
        const f=[g&&o.shiftXFraction?wrapUnit(p[0]+o.shiftXFraction):p[0],
          g&&o.shiftYFraction?wrapUnit(p[1]+o.shiftYFraction):p[1],wrapUnit(p[2]+phases[g])];
        all.push({x:(i+f[0])*pitch[0],y:(j+f[1])*pitch[1],z:(k+f[2])*pitch[2]+g*half,grain:g+1});
      }
    }
  }
  const nearestNeighbor=definition.lattice.nearest(o.a,o.cOverA),overlapCutoff=o.overlapFraction*nearestNeighbor;
  // Discard overlaps only across grains. Keep the site farther from its
  // nearest nominal interface. For equal distances, prefer grain 1 at the
  // periodic seam and grain 2 at the middle interface, independent of repeats.
  const nearest=z=>{
    const ds=Math.min(z,bounds.hi[2]-z), dm=Math.abs(z-half);
    return ds<dm?[ds,1]:[dm,2];
  };
  if(!coherent){
    const order=all.map(a=>{const [distance,preferred]=nearest(a.z);
      return {a,key:Math.round(distance/(o.a*EPS)),tie:a.grain===preferred?0:1};});
    order.sort((a,b)=>b.key-a.key||a.tie-b.tie||a.a.z-b.a.z||a.a.y-b.a.y||a.a.x-b.a.x);
    for(let i=0;i<all.length;i++) all[i]=order[i].a;
  }
  const {atoms,removedByGrain,minDistance}=clean(all,bounds.hi,nearestNeighbor,overlapCutoff);
  const overlapRemovals=removedByGrain[0]+removedByGrain[1];
  if(coherent&&overlapRemovals) throw Error('Unexpected overlap across a coherent twin.');
  // Atom IDs use stable grain and coordinate order, not pruning priority.
  atoms.sort((a,b)=>a.grain-b.grain||a.z-b.z||a.y-b.y||a.x-b.x);
  const metadata={
    version:'polylab-bicrystal-1',geometry:'bicrystal',parent:definition.parent,count:atoms.length,
    pbc:[true,true,true],lattice_parameter:o.a,reference_bounds:bounds,units:'angstrom',
    ...(hcp?{c_over_a:o.cOverA,c_lattice_parameter:o.a*o.cOverA}:{}),
    defect_inserted:false,frozen_atom_ids:[],
    polylab:{
      schema_version:1,preset_id:o.presetId,sigma:definition.sigma,
      boundary_plane_grain_1:[...definition.plane],
      boundary_plane_grain_2:[...(hcp?definition.plane2:definition.axes[1][2])],
      boundary_normal_lab:'z',boundary_positions_A:boundaryPositions,
      boundary_equivalents:'z=0 and z=Lz are the same periodic interface',
      misorientation_axis_grain_1:[...definition.axis],misorientation_axis_lab:definition.axisLab,
      boundary_plane_convention_angle_deg:definition.angleDeg,
      ...(hcp?{
        construction_angle_deg:definition.angleDeg,hexagonal_disorientation_deg:definition.disorientationDeg,
        crystal_index_convention:'Miller–Bravais (h k i l) planes, [u v t w] directions',
        boundary_character:definition.kind,normal_phase_fraction:phases,
        grain_repeat_vectors_crystal_primitive:definition.axes.map(rows=>rows.map(row=>[...row])),
        grain_cartesian_axes_in_lab_order:definition.axes.map(rows=>rows.map(row=>{
          const v=hexCartesian(row,o.cOverA),q=norm(v);return v.map(x=>x/q);
        })),
      }:{cubic_disorientation_deg:definition.disorientationDeg}),
      grain_crystal_axes_in_lab_order:definition.axes.map(rows=>rows.map(row=>hcp?hex4(row):[...row])),
      repeats:{x:o.nx,y:o.ny,z_per_grain:o.nz},
      grain_thickness_A:half,grain_boundary_area_A2:bounds.hi[0]*bounds.hi[1],
      initial_count:initialCount,overlap_removals:overlapRemovals,overlap_removals_by_grain:removedByGrain,
      overlap_cutoff_A:overlapCutoff,min_distinct_atom_distance_A:minDistance,...(definition.parent==='FCC'?{fcc_nearest_neighbor_A:nearestNeighbor}:{
        ...(hcp?{hcp_nearest_neighbor_A:nearestNeighbor}:{bcc_nearest_neighbor_A:nearestNeighbor}),bulk_nearest_neighbor_A:nearestNeighbor,
        rigid_shift_grain_2_in_plane_A:[o.shiftXFraction*pitch[0],o.shiftYFraction*pitch[1]],
        rigid_shift_grain_2_in_plane_fraction:[o.shiftXFraction,o.shiftYFraction],overlap_fraction:o.overlapFraction,
      }),
      overlap_rule:'Remove cross-grain pairs closer than '+(o.overlapFraction===0.7?'0.70':o.overlapFraction)+' times bulk nearest-neighbor distance; prioritize the site farther from the nearest nominal interface, and on ties alternate priority by interface.',
      termination:coherent?'Coherent mirror stacking, one atomic plane at each nominal interface.':
        (hcp?'Two plane-truncated HCP crystals; initial layer phases and rigid shifts recorded.':
          twin?'Plane-terminated twin seed with the recorded rigid shift and overlap cutoff.':
          o.shiftXFraction||o.shiftYFraction?'Midway between ideal atomic planes, with the recorded relative in-plane translation.':
          'Midway between ideal atomic planes, without a relative in-plane translation.'),
      equilibrium_status:'unrelaxed',
    },
  };
  return {atoms,bounds,boundaryPositions,metadata,initialCount,overlapRemovals,minDistance,overlapCutoff};
}
const api=Object.freeze({catalog,defaults,defaultsByParent,limits,estimate,generate});
root.PolyLab=api;
if(typeof module==='object'&&module.exports) module.exports=api;
})(globalThis);
