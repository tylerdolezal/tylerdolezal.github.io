/* Match validation-derived snapshots only to the exact equivalent reference
   cell; changed material, lattice, or repeats use the geometric builder. */
(function(root){
'use strict';
const node=typeof module==='object'&&module.exports;
const frames=node?require('./frame'):root.PolyLabFrame;
const seeds=node?require('./validated-seeds'):root.PolyLabValidatedSeeds;
const key=(id,seed)=>id==='bcc-sigma3-112'&&seed==='mirror'?id+'-mirror':id;
function defaults(id,element,seed){
  const preset=seeds?.[key(id,seed)];
  return preset?.element===element?{...preset.settings}:null;
}
function build(config,element,seed){
  const candidate=seeds?.[key(config.presetId,seed)];
  const matches=candidate?.element===element&&Object.entries(candidate.settings)
    .every(([axis,v])=>Number.isFinite(config[axis])&&Math.abs(config[axis]-v)<1e-10);
  const base=frames.preset(config);
  if(!matches)return base;
  const {positions,lengths,grain1Count}=candidate;
  const atoms=[];
  for(let i=0;i<positions.length;i+=3){
    atoms.push({x:positions[i],y:positions[i+1],z:positions[i+2],grain:i/3<grain1Count?1:2});
  }
  const bounds={lo:[0,0,0],hi:[...lengths]},boundaryPositions=[0,lengths[1]/2];
  const starting_geometry={kind:'benchmark-derived',reference_element:element,potential:candidate.potential,
    reference_structure_sha256:candidate.source_sha256,requires_user_relaxation:true};
  const polylab={...base.metadata.polylab,starting_geometry,equilibrium_status:"requires-relaxation",boundary_positions_A:boundaryPositions,
    grain_thickness_A:lengths[1]/2,grain_boundary_area_A2:lengths[0]*lengths[2],grain_atom_counts:[grain1Count,atoms.length-grain1Count]};
  // Distances and overlap statistics from the lattice generator are not
  // measurements on the benchmark-derived coordinates.
  for(const k of ['min_distinct_atom_distance_A','initial_count','overlap_removals','overlap_removals_by_grain','overlap_cutoff_A','overlap_rule'])delete polylab[k];
  const {minDistance,overlapRemovals,initialCount,overlapCutoff,...other}=base;
  return {...other,atoms,bounds,boundaryPositions,metadata:{...base.metadata,count:atoms.length,reference_bounds:bounds,polylab}};
}
const api=Object.freeze({defaults,build});
root.PolyLabStarter=api;
if(node)module.exports=api;
})(globalThis);
