/* Shared exported/preview cell frame. Kernels use the original construction frame;
   preserving that frame internally keeps CSL seed registry and pruning unchanged. */
(function(root){
'use strict';
const requireHere=typeof module==='object'&&module.exports;
const kernels=()=>requireHere?[require('./core'),require('./custom-core')]:[root.PolyLab,root.PolyLabCustom];
const toAxes=([x,y,z])=>[y,z,x]; // cyclic permutation: determinant +1
const toConstruction=([x,y,z])=>[z,x,y];
const axisLetter={x:'z',y:'x',z:'y'};
const transpose=A=>A[0].map((_,i)=>A.map(row=>row[i]));
const boundsOf=bounds=>({lo:toAxes(bounds.lo),hi:toAxes(bounds.hi)});
function settingsToConstruction(input={},names){
  if(!input||typeof input!=='object'||Array.isArray(input))return input;
  const output={...input};
  names.forEach(k=>delete output[k]);
  names.forEach((k,i)=>{if(Object.hasOwn(input,k))output[names[(i+1)%3]]=input[k];});
  return output;
}
const repeats=['nx','ny','nz'], dimensions=['lx','ly','lz'];
function defaultsFromConstruction(input,names){
  return {...input,...Object.fromEntries(names.map((k,i)=>[k,input[names[(i+1)%3]]]))};
}
function toYNormal(model){
  if(!model?.bounds?.lo||!model?.bounds?.hi||!model.metadata)return model;
  const legacy=model.metadata.polylab??{};
  if(legacy.boundary_normal_lab==='y')return model;
  if(legacy.boundary_normal_lab!=null&&legacy.boundary_normal_lab!=='z')throw Error('Unsupported grain boundary normal in the source frame.');
  const bounds=boundsOf(model.bounds);
  const pl={...legacy,schema_version:2,boundary_normal_lab:'y',boundary_normal_lab_vector:[0,1,0],
    cell_frame:'gb-normal-y-depth-z',in_plane_axes_lab:['x','z'],in_plane_depth_axis_lab:'z'};
  if(pl.boundary_equivalents)pl.boundary_equivalents='y=0 and y=Ly are the same periodic interface';
  if(pl.misorientation_axis_lab)pl.misorientation_axis_lab=axisLetter[pl.misorientation_axis_lab];
  if(pl.orientation_convention)pl.orientation_convention=pl.orientation_convention.replace('Lab z','Lab +y');
  if(pl.repeats)pl.repeats={x:pl.repeats.y,y_per_grain:pl.repeats.z_per_grain,z:pl.repeats.x};
  for(const key of ['grain_crystal_axes_in_lab_order','grain_cartesian_axes_in_lab_order','grain_repeat_vectors_crystal_primitive']){
    if(pl[key])pl[key]=pl[key].map(toAxes);
  }
  for(const key of ['rigid_shift_grain_2_in_plane_A','rigid_shift_grain_2_in_plane_fraction']){
    if(pl[key])pl[key]=[pl[key][1],pl[key][0]];
  }
  if(pl.a_to_lab_matrix){
    pl.a_to_lab_matrix=toAxes(pl.a_to_lab_matrix);
    pl.lab_to_a_matrix=transpose(pl.a_to_lab_matrix);
  }
  return {...model,bounds,
    ...(model.aToLab?{aToLab:toAxes(model.aToLab)}:{}),
    atoms:model.atoms?.map(atom=>({...atom,x:atom.y,y:atom.z,z:atom.x})),
    metadata:{...model.metadata,reference_bounds:bounds,
      ...(Array.isArray(model.metadata.pbc)?{pbc:toAxes(model.metadata.pbc)}:{}),polylab:pl}};
}
function catalogInput(input){
  const o=settingsToConstruction(input,repeats);
  if(o&&typeof o==='object'&&!Array.isArray(o)){
    if(Object.hasOwn(o,'shiftYFraction'))throw Error('Use shiftXFraction or shiftZFraction: y is the boundary normal.');
    delete o.shiftXFraction;delete o.shiftZFraction;
    if(Object.hasOwn(input??{},'shiftXFraction'))o.shiftYFraction=input.shiftXFraction;
    if(Object.hasOwn(input??{},'shiftZFraction'))o.shiftXFraction=input.shiftZFraction;
  }
  return o;
}
function preset(input){return toYNormal(kernels()[0].generate(catalogInput(input)));}
function custom(input){return toYNormal(kernels()[1].generate(settingsToConstruction(input,dimensions)));}
function presetDefaults(parent){
 const e=kernels()[0];return defaultsFromConstruction(e.defaultsByParent[parent]??e.defaults,repeats);
}
function customDefaults(parent){
 const e=kernels()[1];return defaultsFromConstruction(e.defaultsByParent[parent]??e.defaults,dimensions);
}
const api=Object.freeze({toYNormal,toAxes,toConstruction,preset,custom,presetDefaults,customDefaults});
root.PolyLabFrame=api;
if(requireHere)module.exports=api;
})(globalThis);
