/* Geometry-only surface candidates. Coordinates are in Å; periodic x/y, open z.
   A repeated, ideal slab is scanned one in-plane tile at a time. Voronoi edges
   identify bridges, and vertices identify hollow rings (including fourfold
   degeneracies); no diagonal bridge is invented across a square hollow. */
(function(root){
'use strict';
const MAX_SITES=100000, MAX_TILE_ATOMS=512;
const sq=x=>x*x, d2=(a,b)=>sq(a[0]-b[0])+sq(a[1]-b[1]);
const labels={atop:'On-top',bridge:'Bridge','short-bridge':'Short bridge','long-bridge':'Long bridge',
 'fcc-hollow':'FCC hollow','hcp-hollow':'HCP hollow','threefold-hollow':'Threefold hollow',
 'fourfold-hollow':'Fourfold hollow',hollow:'Hollow',trough:'Trough hollow'};
const colors={atop:'#d19b58',bridge:'#68b5a2','short-bridge':'#68b5a2','long-bridge':'#73a6d1',
 'fcc-hollow':'#ac90cc','hcp-hollow':'#e08787','threefold-hollow':'#ac90cc',
 'fourfold-hollow':'#e08787',hollow:'#e4bf75',trough:'#ac90cc'};
function assert(ok,msg){if(!ok)throw Error(msg);}
function wrap(x,L,tol){let v=((x%L)+L)%L;return v<tol||L-v<tol?0:v;}
function key(p,tol){return p.map(v=>Math.round(v/tol)).join(',');}
function nearbyKey(map,p,tol){
 const i=Math.round(p[0]/tol),j=Math.round(p[1]/tol);
 for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++){
  const a=map.get((i+x)+','+(j+y));
  if(a&&d2(a.p,p)<=4*tol*tol)return a;
 }
 return null;
}
function clip(poly,v,tol){
 const c=d2(v,[0,0])/2, f=p=>p[0]*v[0]+p[1]*v[1]-c;
 const out=[];
 for(let i=0;i<poly.length;i++){
  const a=poly[i],b=poly[(i+1)%poly.length],fa=f(a),fb=f(b),ina=fa<=tol,inb=fb<=tol;
  if(ina)out.push(a);
  if(ina!==inb){const t=Math.max(0,Math.min(1,fa/(fa-fb)));out.push([a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1])]);}
 }
 return out.filter((p,i)=>d2(p,out[(i+out.length-1)%out.length])>tol*tol);
}
function scan(model,options={}){
 const md=model?.metadata,dims=model?.dims,a=md?.lattice_parameter;
 const [nx,ny]=options.repeats??[],height=options.height_A??1.8,scope=options.surface??'upper';
 assert(md?.geometry==='slab'&&md.pbc?.join(',')==='true,true,false'&&Array.isArray(model.atoms)&&model.atoms.length&&
  dims?.length===3&&dims.every(v=>Number.isFinite(v)&&v>0)&&Number.isFinite(a)&&a>0,'Generate a valid slab first.');
 assert([nx,ny].every(n=>Number.isSafeInteger(n)&&n>=1&&n<=200),'Invalid in-plane repeats.');
 assert(['upper','lower','both'].includes(scope)&&Number.isFinite(height)&&height>=0.5&&height<=5,'Use an adsorption height from 0.5 to 5 Å.');
 const L=dims.slice(0,2),tile=[L[0]/nx,L[1]/ny],tol=Math.max(1e-8,a*1e-7);
 const norm=(p,box)=>p.map((v,i)=>wrap(v,box[i],tol));
 // Identify the plane levels, then retain only the three outer layers of
 // each face. Interior atoms are not copied into the surface search.
 const planeLevels=new Map();
 for(const atom of model.atoms){
  const z=atom.p[2],k=Math.round(z/tol);if(!planeLevels.has(k))planeLevels.set(k,z);
 }
 const sorted=[...planeLevels.entries()].sort((x,y)=>x[1]-y[1]);
 const layers=[],levelIndex=new Map();
 for(const [k,z] of sorted){
  const last=layers.at(-1);
  if(last&&Math.abs(last.z-z)<2*tol)levelIndex.set(k,layers.length-1);
  else{levelIndex.set(k,layers.length);layers.push({z,atoms:[]});}
 }
 for(let i=0;i<model.atoms.length;i++){
  const atom=model.atoms[i],j=levelIndex.get(Math.round(atom.p[2]/tol));
  if(j<3||j>=layers.length-3)layers[j].atoms.push({p:atom.p.slice(0,2),id:i+1,element:atom.element});
 }
 assert(layers.length>=2,'At least two distinct slab planes are required.');
 function makeBasis(layer){
  const map=new Map();
  for(const atom of layer.atoms){
   const p=norm(atom.p,tile);
   if(!nearbyKey(map,p,tol))map.set(key(p,tol),{p});
  }
  const basis=[...map.values()].map(q=>q.p);
  assert(basis.length>0&&basis.length<=MAX_TILE_ATOMS,'Too many atoms in the surface repeat tile.');
  assert(basis.length*nx*ny===layer.atoms.length,'Could not verify the repeated surface plane.');
  return basis;
 }
 const output=[],faces=[];
 for(const side of scope==='both'?['upper','lower']:[scope]){
  const sign=side==='upper'?1:-1,at=i=>layers[side==='upper'?layers.length-1-i:i],plane=at(0),z=plane.z+sign*height;
  assert(z>tol&&z<dims[2]-tol,'Not enough vacuum on the '+side+' surface for this height. Increase vacuum padding or lower the adsorption height.');
  const basis=makeBasis(plane),nears=makeBasis(at(1)),third=layers.length>2?makeBasis(at(2)):[];
  const images=b=>b.flatMap(p=>[-2,-1,0,1,2].flatMap(i=>[-2,-1,0,1,2].map(j=>[p[0]+i*tile[0],p[1]+j*tile[1]])));
  const img=images(basis),sub=images(nears),sub3=images(third);
  let nearest=Infinity;
  for(const o of basis)for(const p of img){let d=d2(p,o);if(d>tol*tol)nearest=Math.min(nearest,Math.sqrt(d));}
  assert(Number.isFinite(nearest)&&nearest>tol,'Degenerate surface lattice.');
  const candidates=new Map(),mergeTol=1e-4*a;
  function add(q,kind,support){
   const p=norm(q,tile);
   let existing=nearbyKey(candidates,p,mergeTol);
   if(!existing&&(p.some((v,i)=>v<2*mergeTol||tile[i]-v<2*mergeTol))){
    for(const i of [-1,0,1])for(const j of [-1,0,1])if(i||j)existing??=nearbyKey(candidates,[p[0]+i*tile[0],p[1]+j*tile[1]],mergeTol);
   }
   // All realizations of the same physical site must agree on the topology.
   if(existing){assert(existing.kind===kind,'Inconsistent periodic surface topology.');return;}
   const shift=p.map((v,i)=>v-q[i]);
   candidates.set(key(p,mergeTol),{p,kind,support:support.map(a=>a.map((v,i)=>v+shift[i]))});
  }
  // Use precise clipping and a separate, physical near-degeneracy tolerance.
  const squareTol=1e-10*a*Math.max(...tile,a);
  function classifyHollow(q,count){
   if(count===3){
    if((md.parent==='FCC'&&md.surface_family==='111')||(md.parent==='HCP'&&md.surface_family==='0001')){
     if(sub.some(p=>d2(p,q)<16*tol*tol))return 'hcp-hollow';
     // FCC-stacking label is geometric; on basal HCP the other hollow is
     // called FCC-like even though there is no third-layer atom below it.
     if(md.parent==='HCP'||sub3.some(p=>d2(p,q)<16*tol*tol))return 'fcc-hollow';
    }
    return 'threefold-hollow';
   }
   if(count===4)return md.parent==='FCC'&&md.surface_family==='110'?'trough':'fourfold-hollow';
   return 'hollow';
  }
  // Normalize before comparing hollow labels against the neighboring planes.
  for(const o of basis){
   add(o,'atop',[o]);
   const others=img.filter(q=>d2(q,o)>tol*tol).map(q=>({q,v:q.map((v,i)=>v-o[i])})).sort((a,b)=>d2(a.v,[0,0])-d2(b.v,[0,0]));
   let poly=[[-tile[0]/2,-tile[1]/2],[tile[0]/2,-tile[1]/2],[tile[0]/2,tile[1]/2],[-tile[0]/2,tile[1]/2]];
   for(const {v} of others){
    if(!poly.length)break;
    const radius=Math.max(...poly.map(p=>Math.hypot(...p)));
    if(Math.hypot(...v)>2*radius+tol)break;
    poly=clip(poly,v,squareTol);
   }
   assert(poly.length>=3,'Could not construct periodic surface neighbors.');
   for(let i=0;i<poly.length;i++){
    const u=poly[i],v=poly[(i+1)%poly.length];
    if(d2(u,v)>16*mergeTol*mergeTol){
     const mid=[(u[0]+v[0])/2,(u[1]+v[1])/2];
     // A nonzero Voronoi edge corresponds to a genuine shared neighbor face.
     const matches=others.filter(({v})=>Math.abs(mid[0]*v[0]+mid[1]*v[1]-d2(v,[0,0])/2)<squareTol*4);
     for(const {q} of matches){
      const len=Math.sqrt(d2(o,q)),kind=md.parent==='FCC'&&md.surface_family==='110'?
       (len<=nearest+tol*8?'short-bridge':'long-bridge'):'bridge';
      add(o.map((x,j)=>(x+q[j])/2),kind,[o,q]);
     }
    }
    const q=u.map((x,j)=>x+o[j]),r=d2(q,o);
    const support=img.filter(p=>Math.abs(Math.sqrt(d2(p,q))-Math.sqrt(r))<=mergeTol);
    if(support.length>=3)add(q,classifyHollow(norm(q,tile),support.length),support);
   }
  }
  assert(candidates.size*nx*ny+output.length<=MAX_SITES,'Too many adsorption sites. Reduce the in-plane repeat count or select one surface (100,000 candidate limit).');
  const points=[...candidates.values()].sort((u,v)=>u.p[1]-v.p[1]||u.p[0]-v.p[0]||u.kind.localeCompare(v.kind));
  const hostMap=new Map();
  for(const atom of plane.atoms){
   const p=norm(atom.p,L);hostMap.set(key(p,tol),{...atom,p});
  }
  for(let j=0;j<ny;j++)for(let i=0;i<nx;i++)for(const site of points){
   const t=[i*tile[0],j*tile[1]],p=norm(site.p.map((x,k)=>x+t[k]),L);
   const neighbors=site.support.map(q=>{
    const unwrapped=q.map((x,k)=>x+t[k]),w=norm(unwrapped,L),atom=nearbyKey(hostMap,w,tol);
    assert(atom,'Surface site does not match its generating host.');
    return {atom_id:atom.id,element:atom.element,periodic_image_xy:unwrapped.map((v,k)=>Math.round((v-w[k])/L[k]))};
   }).sort((u,v)=>u.atom_id-v.atom_id||u.periodic_image_xy[0]-v.periodic_image_xy[0]||u.periodic_image_xy[1]-v.periodic_image_xy[1]);
   output.push({id:'A'+String(output.length+1).padStart(6,'0'),side,kind:site.kind,
    position_A:[...p,z],height_A:height,surface_plane_z_A:plane.z,coordination:neighbors.length,
    surface_neighbors:neighbors,occupancy:null});
  }
  faces.push({side,plane_z_A:plane.z,surface_atom_count:plane.atoms.length,site_count:points.length*nx*ny,
   frozen:plane.atoms.every(q=>model.atoms[q.id-1].fixed)});
 }
 return {schema:'simsforge.adsorption-sites.v1',frame:'slab-normal-z',geometry_source:'unrelaxed-generated-slab',
  parent:md.parent,prototype:md.prototype??null,surface_family:md.surface_family,surface_indices:md.surface_indices,
  lattice_parameter_A:a,host_atom_count:model.atoms.length,host_id_max:model.atoms.length,bounds:{lo:[0,0,0],hi:[...dims]},
  pbc:[true,true,false],host_reference:model.atoms.map((a,i)=>[i+1,...a.p]),search:{method:'periodic-outermost-plane-voronoi.v1',surface:scope,initial_height_A:height,
   repeats_xy:[nx,ny],near_degenerate_merge_A:1e-4*a,scope:'outermost atomic plane on each selected face'},faces,sites:output,
  caveat:'Geometric seeds only; not energy-ranked, not relaxed, and fixed geometric sites for constrained adsorption MC. Open or reconstructed surfaces may require additional adsorption candidates.'};
}
const api=Object.freeze({scan,labels,colors});
root.SFAdsorption=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
