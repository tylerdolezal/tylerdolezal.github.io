/* Trial bulk interstitial paths in an ideal periodic Cartesian FCC host. */
(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.DiffusionFCC = api;
})(globalThis, function () {
  'use strict';
  const mod = (x, size) => ((x % size) + size) % size;
  const dist = (x,y) => Math.hypot(...x.map((v,i)=>v-y[i]));
  const validVector = val => Array.isArray(val) && val.length === 3 && val.every(Number.isFinite);
  const coords = atom => [atom.x, atom.y, atom.z];
  const fail = message => { throw Error(message); };

  function verify(model) {
    if (!model || model.source !== 'crystal') fail('Ideal FCC symmetry requires a crystalLab bulk host.');
    const meta = model.metadata || {};
    if ((meta.geometry && meta.geometry !== 'bulk') || (meta.parent && meta.parent !== 'FCC') ||
        meta.prototype || meta.defect_inserted || meta.defect || meta.mechanical?.enabled ||
        meta.frozen_atom_ids?.length || meta.surface_indices) {
      fail('Ideal FCC symmetry requires an unmodified FCC bulk crystal, not an ordered, surface, or defect structure.');
    }
    if ([meta.composition, meta.requested_composition].some(c=>c && Object.values(c).filter(n=>typeof n==='number'&&n>0).length>1)) {
      fail('Ideal FCC symmetry does not apply to a multicomponent alloy.');
    }
    const a = model.latticeParameter;
    if (!Number.isFinite(a) || a <= 0) fail('A positive FCC lattice parameter in angstroms is required.');
    const eps = 1e-7 * a;
    if (!Array.isArray(model.pbc) || model.pbc.length !== 3 || !model.pbc.every(x=>x===true)) {
      fail('Ideal FCC symmetry requires three periodic directions.');
    }
    const lo = model.bounds?.lo, hi = model.bounds?.hi;
    const tilt = model.bounds?.tilt;
    if (!validVector(lo) || !validVector(hi) ||
        (tilt != null && tilt !== false && (!Array.isArray(tilt) || tilt.length !== 3 || tilt.some(x=>x!==0))) ||
        ['xy','xz','yz'].some(k=>model.bounds[k] != null && model.bounds[k] !== 0)) {
      fail('Use an orthogonal Cartesian FCC crystal box.');
    }
    const box = hi.map((x,i)=>x-lo[i]), counts = box.map(x=>Math.round(x/a));
    if (counts.some((n,i)=>!Number.isSafeInteger(n)||n<1||Math.abs(box[i]-n*a)>eps)) {
      fail('Each FCC box length must be an integer multiple of the lattice parameter.');
    }
    if (!Array.isArray(model.atoms) || model.atoms.length !== 4*counts.reduce((v,n)=>v*n,1)) {
      fail('The host does not have all sites of a complete FCC lattice.');
    }
    const atoms = model.atoms, first = atoms[0];
    if (!first || !Number.isSafeInteger(first.type) || first.type <= 0 ||
        atoms.some(atom => atom?.type !== first.type)) {
      fail('Ideal FCC symmetry does not apply to an alloy or undefined atom types.');
    }
    const origin = coords(first), half = a/2;
    if (!validVector(origin)) fail('The FCC host contains an invalid atomic position.');
    const grid = counts.map(n=>2*n);
    const key = ix => (mod(ix[0],grid[0])*grid[1]+mod(ix[1],grid[1]))*grid[2]+mod(ix[2],grid[2]);
    const lookup = new Uint32Array(grid.reduce((x,n)=>x*n,1));
    for (let j=0;j<atoms.length;j++) {
      const pos = coords(atoms[j]);
      if (!validVector(pos) || pos.some((x,i)=>x<lo[i]-eps||x>hi[i]+eps)) {
        fail('An FCC coordinate is non-finite or outside its periodic box.');
      }
      const ix = pos.map((x,i)=>Math.round((x-origin[i])/half));
      if (ix.some((n,i)=>Math.abs(pos[i]-(origin[i]+n*half))>eps) || mod(ix[0]+ix[1]+ix[2],2)!==0) {
        fail('The actual atom positions do not occupy an ideal Cartesian FCC lattice.');
      }
      const k=key(ix);
      if(lookup[k]) fail('Two atoms occupy the same periodic FCC lattice site.');
      lookup[k]=j+1;
    }
    return {a,eps,lo,hi,box,atoms,origin,half,key,lookup,counts};
  }

  function segmentClearance(start,end,host) {
    const {origin,half,a,box,key,lookup,atoms}=host;
    const mins=start.map((v,i)=>Math.floor((Math.min(v,end[i])-a-origin[i])/half));
    const maxs=start.map((v,i)=>Math.ceil((Math.max(v,end[i])+a-origin[i])/half));
    const direction=end.map((v,i)=>v-start[i]);
    const norm=direction.reduce((s,x)=>s+x*x,0);
    let closest={distance_A:Infinity};
    for(let i=mins[0];i<=maxs[0];i++) for(let j=mins[1];j<=maxs[1];j++) for(let k=mins[2];k<=maxs[2];k++) {
      const ix=[i,j,k], h=lookup[key(ix)]; if(!h) continue;
      const atom=atoms[h-1];
      // Lift observed atom, not just its nominal site, to the image near ix.
      const atomPoint=coords(atom).map((v,d)=>v+Math.round((origin[d]+ix[d]*half-v)/box[d])*box[d]);
      const projection=direction.reduce((s,x,d)=>s+x*(atomPoint[d]-start[d]),0)/norm;
      const fraction=Math.max(0,Math.min(1,projection));
      const point=start.map((v,d)=>v+fraction*direction[d]);
      const distance=dist(point,atomPoint);
      if(distance<closest.distance_A) closest={distance_A:distance,atomId:atom.id,atomPoint_A:atomPoint,
        pathPoint_A:point,segmentFraction:fraction};
    }
    return closest;
  }

  function paths(model, options={}) {
    const host=verify(model),{a,lo,hi,box,origin,eps}=host;
    // Put a conventional octahedron near the center but use observed lattice origin.
    const start=origin.map((v,i)=>{
      const nominal=v+a/2;
      const center=(lo[i]+hi[i])/2;
      return lo[i]+mod(nominal+Math.round((center-nominal)/a)*a-lo[i],box[i]);
    });
    const sign = start.map((s,i)=>s+a/2<=hi[i]+eps?1:-1);
    const end = [start[0]+sign[0]*a/2,start[1]+sign[1]*a/2,start[2]];
    const tet = [start[0]+sign[0]*a/4,start[1]+sign[1]*a/4,start[2]+sign[2]*a/4];
    const create=(id,family,waypoints,siteSequence)=>{
      const segments=waypoints.slice(1).map((p,i)=>segmentClearance(waypoints[i],p,host));
      return {id,family,region:'bulk',waypoints_A:waypoints,siteSequence,
        clearance_A:Math.min(...segments.map(v=>v.distance_A)),
        distance_A:waypoints.slice(1).reduce((sum,p,i)=>sum+dist(waypoints[i],p),0),
        endpointDistance_A:dist(start,end),segmentClearances_A:segments.map(s=>s.distance_A),
        clearanceWitnesses:segments};
    };
    return {mode:'ideal-fcc-symmetry',paths:[
      create('fcc-bulk-o-o','O → O',[start,end],['O','O']),
      create('fcc-bulk-o-t-o','O → T → O',[start,tet,end],['O','T','O'])
    ],warnings:['Geometric trial seeds only. The waypoints and host clearances do not establish a minimum-energy path or migration barrier.']};
  }
  return {paths};
});
