/* Standalone native LAMMPS replica protocol; shared by Designer and compiler. */
(function(root){
'use strict';
const io=()=>typeof module!=='undefined'?require('../diffusion/io'):root.DiffusionIO;
const defaults=Object.freeze({images:7,spring_eV_A2:1,ftol_eV_A:0.01});
const positive=x=>typeof x==='number'&&Number.isFinite(x)&&x>0;
const vec=x=>Array.isArray(x)&&x.length===3&&x.every(Number.isFinite);
function errors(s,seed){
 const e=[];
 if(!Number.isSafeInteger(s.images)||s.images<3||s.images>33)e.push('Choose 3–33 images, including endpoints.');
 if(!positive(s.spring_eV_A2))e.push('Enter a positive spring constant.');
 if(!positive(s.ftol_eV_A))e.push('Enter a positive force tolerance.');
 if(!(seed?.schema==='simsforge.diffusion-seed.v1'&&seed.mechanism==='interstitial'))e.push('Send a selected DiffusionLab path to Simulation Designer.');
 return e;
}
function build({stage:s,seed,structure,dataText,parsed,boundary,guided}){
 const e=errors(s,seed);if(e.length)throw Error(e.join(' '));
 if(guided)throw Error('NEB is available in Custom Build only.');
 const flags=seed.lammps_boundary, probe=seed.probe, pbc=boundary.map(x=>x==='p');
 const {lo,hi,atoms,atomTypes}=parsed;
 const same=(a,b)=>Math.abs(a-b)<1e-7;
 if(!Array.isArray(flags)||flags.length!==3||flags.some((f,i)=>f!==boundary[i]))
  throw Error('Use the boundary conditions of the transferred DiffusionLab path.');
 if(!vec(seed.bounds?.lo)||!vec(seed.bounds?.hi)||lo.some((x,i)=>!same(x,seed.bounds.lo[i])||!same(hi[i],seed.bounds.hi[i]))||
  seed.number_of_host_atoms+1!==atoms.size||atoms.size!==structure.atom_count||probe?.type!==atomTypes||
  atoms.get(probe?.id)?.type!==probe.type||!vec(seed.image_positions_wrapped_A?.[0])||
  !atoms.get(probe.id).position.every((x,i)=>same(x,seed.image_positions_wrapped_A[0][i]))||
  /^\s*\S+\s+\S+\s+\S+\s+xy\s+xz\s+yz\s*$/m.test(dataText))throw Error('The path no longer matches the DiffusionLab structure. Transfer it again.');
 const xyz=io().interpolate(seed.waypoints_unwrapped_A,s.images);
 if(seed.grain_boundary_scope)io().verifyCentralScope(seed.grain_boundary_scope,xyz,{lo,hi},pbc);
 const wrapped=xyz.map((p,j)=>p.map((x,i)=>{
  const len=hi[i]-lo[i];
  if(pbc[i]){
   if(j&&Math.abs(x-xyz[j-1][i])>=len/2-1e-9)throw Error('Increase image count to avoid an ambiguous periodic hop.');
   return lo[i]+((x-lo[i])%len+len)%len;
  }
  if(x<lo[i]||x>=hi[i])throw Error('A seed image falls outside a nonperiodic face.');
  return x;
 }));
 if(!wrapped[0].every((x,i)=>same(x,atoms.get(probe.id).position[i])))throw Error('The selected path does not start at the imported probe position.');
 const endpointTol=Math.min(s.ftol_eV_A/4,0.005);
 const n=s.images, files={};
 const format=p=>p.map(x=>Number(x.toPrecision(15))).join(' ');
 const delta=wrapped[0].map((x,i)=>{const v=wrapped.at(-1)[i]-x,l=hi[i]-lo[i];return pbc[i]?v-l*Math.round(v/l):v});
 if(Math.hypot(...delta)<0.2)throw Error('The trial endpoints are not distinct.');
 for(const [i,p] of wrapped.entries())files['neb_seed_'+String(i+1)+'.in']='set atom '+probe.id+' x '+format([p[0]])+' y '+format([p[1]])+' z '+format([p[2]])+'\n';
 const padded=['x','y','z'].filter((_,i)=>!pbc[i]).map(a=>a+' delta -5 5').join(' ');
 const log='results/neb';
 files['main.in']=[
  '# Standalone climbing-image NEB. Run with '+n+' MPI ranks and -partition '+n+'x1.',
  'units metal','dimension 3','atom_style atomic','atom_modify map hash',
  'boundary '+pbc.map(p=>p?'p':'f').join(' '),'read_data configuration/structure.data',
  padded?'change_box all '+padded+' units box':'# Fully periodic: fixed simulation cell',
  'include sims_file/potential.mod','variable im world '+wrapped.map((_,i)=>i+1).join(' '),
  'include sims_file/neb_seed_${im}.in','thermo_style custom step atoms pe fnorm fmax','thermo_modify norm no lost error flush yes',
  'thermo 100','min_style cg',
  ...[1,n].flatMap(i=>[
    'partition yes '+i+' minimize 0 '+endpointTol+' 3000 30000',
    'partition yes '+i+' write_dump all custom results/endpoint_'+i+'.dump id type x y z fx fy fz modify sort id format float %.15g'
  ]),
  'reset_timestep 0','min_style quickmin','min_modify dmax 0.05','timestep 0.002',
  'fix dl_band all neb '+s.spring_eV_A2+' parallel neigh',
  'neb 0 '+s.ftol_eV_A+' 6000 8000 50 none',
  'unfix dl_band','include sims_file/postprocess.in',''
 ].join('\n');
 files['postprocess.in']='write_data '+log+'_image_${im}.data nocoeff\n';
 files['neb_plan.json']=JSON.stringify({schema:'simsforge.neb.v1',image_count:n,force_tolerance_eV_A:s.ftol_eV_A,
  endpoint_tolerance_eV_A:endpointTol,spring_eV_A2:s.spring_eV_A2,probe,bounds:{lo,hi},pbc,
  atom_count:atoms.size,path_id:seed.path_id,region:seed.region,family:seed.family,source:seed.source,
  ...(seed.grain_boundary_scope?{grain_boundary_scope:seed.grain_boundary_scope}:{}),
  seed_endpoints_A:[wrapped[0],wrapped.at(-1)],seed_hop_distance_A:Math.hypot(...delta)},null,2)+'\n';
 return files;
}
const batchSchema='simsforge.neb-batch.v1';
function batchPaths(primary, seeds){
 if(seeds==null)return null;
 if(!Array.isArray(seeds)||seeds.length<2||seeds.length>80||
    !primary||JSON.stringify(primary)!==JSON.stringify(seeds[0]))
   throw Error('The NEB selection no longer matches the project. Transfer the paths again from DiffusionLab.');
 const ids=new Set();
 for(const seed of seeds){
  const id=seed?.path_id;
  if(typeof id!=='string'||! /^[A-Za-z0-9_-]{1,64}$/.test(id)||ids.has(id)||
    seed.origin!==primary.origin||seed.source!==primary.source||
    seed.probe?.id!==primary.probe?.id||seed.probe?.type!==primary.probe?.type||seed.probe?.element!==primary.probe?.element||
    JSON.stringify(seed.atom_types)!==JSON.stringify(primary.atom_types)||
    JSON.stringify(seed.grain_boundary_scope)!==JSON.stringify(primary.grain_boundary_scope))
    throw Error('NEB paths need distinct IDs and the same host and probe. Transfer the selection again.');
  ids.add(id);
 }
 return seeds;
}
function buildBatch(input,seeds){
 const paths=batchPaths(input.seed,seeds);
 if(!paths)return build(input);
 let files={};
 const plans=paths.map((seed,index)=>{
  const slot=String(index+1).padStart(3,'0');
  const position=seed.image_positions_wrapped_A?.[0];
  const id=seed.probe?.id;
  const atoms=input.parsed.atoms;
  const original=atoms.get(id);
  if(!original||!vec(position))throw Error('Invalid NEB probe for '+seed.path_id+'.');
  let pathFiles;
  // All paths start from the same host, with the probe set explicitly in each
  // replica before endpoint minimization. Only the first seed is stored in data.
  try{
   if(index)atoms.set(id,{...original,position});
   pathFiles=build({...input,seed});
  }catch(err){throw Error(seed.path_id+': '+err.message);}
  finally{if(index)atoms.set(id,original);}
  const plan=JSON.parse(pathFiles['neb_plan.json']);
  for(let j=1;j<=plan.image_count;j++)files['neb_'+slot+'_seed_'+j+'.in']=pathFiles['neb_seed_'+j+'.in'];
  if(!index){
   files['main.in']=pathFiles['main.in'].replace('sims_file/neb_seed_', 'sims_file/neb_${sfnebslot}_seed_')
    .replaceAll('results/', '${sfnebout}/');
   files['postprocess.in']=pathFiles['postprocess.in'].replaceAll('results/', '${sfnebout}/');
  }
  const idLabel=typeof seed.family==='string'&&seed.family?seed.path_id+' · '+seed.family:seed.path_id;
  return {id:seed.path_id,label:idLabel,slot,directory:'neb-paths/'+slot+'-'+seed.path_id,plan};
 });
 files['neb_plan.json']=JSON.stringify({schema:batchSchema,image_count:input.stage.images,paths:plans},null,2)+'\n';
 return files;
}
const api=Object.freeze({defaults,errors,build,buildBatch,batchPaths});root.SFNEB=api;
if(typeof module!=='undefined')module.exports=api;
})(globalThis);
