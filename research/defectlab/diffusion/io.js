/* diffusionLab import, path dispatch, and trial NEB image export. */
(function(root){
'use strict';
const node=typeof module==='object'&&module.exports;
const axes=['x','y','z'],MAX_ATOMS=200000,MAX_FILE_BYTES=25*1024*1024;
const probes=Object.freeze({H:1.00794,B:10.81,C:12.011,N:14.007,O:15.999});
const own=(o,k)=>Object.hasOwn(o,k),finite=Number.isFinite;
const fail=m=>{throw Error(m);};
const width=(lo,hi)=>hi.map((v,i)=>v-lo[i]);
const wrap=(q,lo,L)=>q>=lo&&q<lo+L?q:lo+((q-lo)%L+L)%L;
const clean=x=>String(Object.is(x,-0)?0:x);
function sourceOf(header,md,origin){
 const known=v=>/polylab/i.test(v)?'poly':/dislolab|defectlab/i.test(v)?'dislo':/crystallab/i.test(v)?'crystal':null;
 return known(header)??known(origin)??(md.polylab||md.geometry==='bicrystal'?'poly':md.defect||md.mechanical||md.exportBounds?'dislo':
  ['bulk','surface','slab'].includes(md.geometry)&&md.parent?'crystal':'unknown');
}
function parse(dataText,metadata={},origin='Manual import'){
 if(!metadata||typeof metadata!=='object'||Array.isArray(metadata))fail('Choose a laboratory metadata JSON object.');
 if(typeof dataText!=='string'||!dataText.length||dataText.length>MAX_FILE_BYTES)fail('Import a LAMMPS atomic data file under 25 MiB.');
 if(metadata.units&&metadata.units!=='angstrom'&&metadata.units!=='Å')fail('diffusionLab expects coordinates in Å.');
 const lines=dataText.trimEnd().split(/\r?\n/),header=(lines[0]??'').trim();
 const ids=new Set(),masses={},raw=[],box={};
 let n=0,nt=0,section='';
 for(const input of lines.slice(1)){
  let [body,note='']=input.split('#',2);body=body.trim();if(!body)continue;
  const tok=body.split(/\s+/);let match;
  if((match=body.match(/^(\d+)\s+atoms$/))){n=Number(match[1]);continue;}
  if((match=body.match(/^(\d+)\s+atom types$/))){nt=Number(match[1]);continue;}
  if(/\bxy\s+xz\s+yz$|\b(?:avec|bvec|cvec|abc origin)$/.test(body))fail('diffusionLab currently needs an orthogonal cell.');
  if(/^[1-9]\d*\s+(?:bonds|angles|dihedrals|impropers)$/.test(body))fail('diffusionLab currently needs nonbonded atom_style atomic data.');
  if((match=body.match(/^(\S+)\s+(\S+)\s+([xyz])lo\s+\3hi$/))){box[match[3]]=match.slice(1,3).map(Number);continue;}
  if(/^[A-Za-z]/.test(body)){
    section=body;
    if(section==='Atoms'&&note.trim()&&note.trim()!=='atomic')fail('Only LAMMPS atom_style atomic is supported.');
    continue;
  }
  if(section==='Masses'){
    const [type,mass]=tok.map(Number);
    if(!Number.isSafeInteger(type)||type<1||own(masses,type)||!finite(mass)||mass<=0)fail('Invalid or duplicate LAMMPS mass entry.');
    masses[type]={mass,element:/^[A-Z][a-z]?$/.test(note.trim())?note.trim():null};
  }else if(section==='Atoms'){
    const [id,type,x,y,z,...extra]=tok.map(Number);
    if(![5,8].includes(tok.length)||!Number.isSafeInteger(id)||id<1||ids.has(id)||
      !Number.isSafeInteger(type)||type<1||![x,y,z].every(finite)||extra.some(v=>!Number.isSafeInteger(v)))fail('Invalid or duplicate atomic coordinate row.');
    raw.push({id,type,x,y,z});ids.add(id);
    if(raw.length>MAX_ATOMS)fail('Use a structure with at most 200,000 host atoms.');
  }
 }
 if(!Number.isSafeInteger(n)||n<1||n!==raw.length||!Number.isSafeInteger(nt)||nt<1||Object.keys(masses).length!==nt||
   Object.keys(masses).some(k=>+k>nt)||raw.some(r=>!own(masses,r.type))||
   axes.some(k=>!box[k]?.every(finite)||box[k][0]>=box[k][1]))fail('The LAMMPS atom count, types, masses or box bounds do not match the data.');
 if(metadata.count!=null&&Number(metadata.count)!==n)fail('Metadata atom count does not match this structure. Use the matching JSON.');
 const bounds={lo:axes.map(k=>box[k][0]),hi:axes.map(k=>box[k][1])};
 const boundary=metadata.diffusion_boundary??metadata.lammps_boundary;
 const hasB=Array.isArray(boundary)&&boundary.length===3&&boundary.every(v=>['p','m','s','f'].includes(v));
 const flags=metadata.pbc;
 const hasP=Array.isArray(flags)&&flags.length===3&&flags.every(v=>typeof v==='boolean');
 if(hasP&&hasB&&flags.some((v,i)=>v!==(boundary[i]==='p')))fail('Metadata specifies inconsistent periodic boundaries.');
 const pbc=hasP?flags.slice():hasB?boundary.map(k=>k==='p'):[false,false,false];
 const mode=hasB?boundary.slice():pbc.map(v=>v?'p':'m');
 const label=sourceOf(header,metadata,String(origin)),notes=[];
 if(!hasP&&!hasB)notes.push('No periodic flags were supplied; all axes are treated as free. Import matching laboratory JSON to recover periodic geometry.');
 if(label==='poly'&&!['y','z'].includes(metadata.polylab?.boundary_normal_lab)){
   notes.push('Metadata lacks a boundary normal; the local search cannot identify the interface automatically.');
 }
 const L=width(bounds.lo,bounds.hi),range=metadata.polylab_export?.grain_atom_ids;
 for(const [k,info] of Object.entries(metadata.atom_types??{})){
   const e=typeof info==='string'?info:info?.element;
   if(own(masses,k)&&!masses[k].element&&typeof e==='string'&&/^[A-Z][a-z]?$/.test(e))masses[k].element=e;
 }
 const atoms=raw.sort((a,b)=>a.id-b.id).map(q=>{
   const p={...q};
   axes.forEach((k,i)=>{
     if(pbc[i])p[k]=wrap(q[k],bounds.lo[i],L[i]);
     else {
       if(q[k]<bounds.lo[i]-1e-6||q[k]>bounds.hi[i]+1e-6)fail('A host atom lies outside a free cell face.');
       p[k]=Math.max(bounds.lo[i],Math.min(bounds.hi[i],q[k]));
     }
   });
   for(const g of [1,2]){
     const r=range?.[g];
     if(Array.isArray(r)&&r.length===2&&q.id>=r[0]&&q.id<=r[1])p.grain=g;
   }
   return p;
 });
 const a=Number(metadata.lattice_parameter??metadata.a);
 return {atoms,bounds,pbc,boundary:mode,metadata,source:label,origin:String(origin).slice(0,200),
   latticeParameter:finite(a)&&a>0?a:null,atomicTypes:nt,masses,notes,sourceHeader:header.slice(0,200)};
}
async function readProject(p){
 if(!p?.data||typeof p.data.text!=='function')fail('No active laboratory structure is available.');
 if(p.data.size>MAX_FILE_BYTES)fail('The active structure exceeds 25 MiB.');
 const md={...(p.metadata??{})},selection=p.design?.structure?.boundary;
 if(Array.isArray(selection)&&selection.length===3&&selection.every(v=>['p','m','s','f'].includes(v))&&!p.geometryChanged){
   md.pbc=selection.map(k=>k==='p');md.diffusion_boundary=selection.slice();delete md.lammps_boundary;
 }
 for(const [key,value] of Object.entries(p.design?.structure?.atom_types??{})){
   const e=value?.element;
   if(!p.geometryChanged&&typeof e==='string'&&/^[A-Z][a-z]?$/.test(e))md.atom_types={...md.atom_types,[key]:e};
 }
 return parse(await p.data.text(),md,p.configuration_origin??'Active project');
}
function generate(model,options={}){
 if(!model?.atoms?.length)fail('Load a laboratory structure first.');
 const crystal=node?require('./fcc-paths'):root.DiffusionFCC;
 const local=node?require('./local-paths'):root.DiffusionLocal;
 let rejected=null;
 if(model.source==='crystal'&&model.metadata.geometry==='bulk'&&model.metadata.parent==='FCC'){
   if(!crystal)fail('The ideal FCC path module did not load.');
   try{
     const result=crystal.paths(model,options);
     if(result?.paths?.length)return {...result,warnings:[...model.notes,...(result.warnings??[])]};
   }catch(e){rejected=e.message;}
 }
 if(!local)fail('The local geometric path module did not load.');
 const result=local.paths(model,options);
 return {...result,warnings:[...model.notes,...(rejected?['Ideal FCC symmetry not assumed: '+rejected]:[]),...(result.warnings??[])]};
}
function interpolate(points,count){
 if(!Array.isArray(points)||points.length<2||points.some(p=>!Array.isArray(p)||p.length!==3||!p.every(finite)))fail('Trial path has invalid waypoints.');
 if(!Number.isSafeInteger(count)||count<3||count>33||count<points.length)fail('Choose 3–33 images, with at least one image at each waypoint.');
 const L=points.slice(1).map((p,i)=>Math.hypot(...p.map((x,j)=>x-points[i][j])));
 if(L.some(l=>l<1e-7))fail('Trial path repeats a waypoint.');
 const total=L.reduce((s,x)=>s+x,0),free=count-points.length;
 // Allocate at least one interval to each segment, then distribute extra
 // intervals by length. This preserves the tetra waypoint even for even counts.
 const target=L.map(v=>free*v/total),more=target.map(Math.floor);
 const order=target.map((v,i)=>({i,v:v-more[i]})).sort((a,b)=>b.v-a.v||a.i-b.i);
 const rest=free-more.reduce((s,x)=>s+x,0);
 for(let j=0;j<rest;j++)more[order[j].i]++;
 const out=[points[0].slice()];
 for(let i=0;i<L.length;i++){
   const n=1+more[i];
   for(let j=1;j<=n;j++){
    const t=j/n,p=points[i],q=points[i+1];out.push(j===n?q.slice():p.map((x,d)=>x+t*(q[d]-x)));
   }
 }
 return out;
}
const EPS=1e-7;
function verifyCentralScope(scope,points,bounds,pbc){
 if(!scope)return;
 const low=bounds?.lo?.[1],high=bounds?.hi?.[1],c=scope.central_A,s=scope.seam_A,r=scope.y_range_A;
 if(scope.mode!=='central-only'||scope.axis!=='y'||!pbc?.[1]||![low,high,c,s].every(finite)||
    !(low<c&&c<high)||Math.abs(s-low)>EPS||!Array.isArray(r)||r.length!==2||!r.every(finite)||
    r[0]<(low+c)/2-EPS||r[1]>(high+c)/2+EPS||r[0]>c||r[1]<c||
    !Array.isArray(points)||points.some(p=>!finite(p?.[1])||p[1]<r[0]-EPS||p[1]>r[1]+EPS))
   fail('The path leaves the central grain boundary corridor or crosses the periodic y seam. Regenerate the paths from the matching polyLab host.');
}
function seedManifest(model,path,opts={}){
 const el=opts.element??'H',images=opts.images??7;
 if(!own(probes,el))fail('Choose H, B, C, N, or O as the trial probe.');
 if(!path||path.mechanism==='vacancy'||path.vacancy_atom_id!=null)fail('This preview exports interstitial trial paths only.');
 const r=interpolate(path.waypoints_A,images);
 const {lo,hi}=model.bounds,L=width(lo,hi),pbc=model.pbc;
 const pol=model.metadata?.polylab,scope=path.grain_boundary_scope;
 if(pol?.ignore_pbc_gb===true&&(!scope||scope.central_A!==pol.boundary_positions_A?.[1]||pol.boundary_normal_lab!=='y'))
  fail('This path was not generated for the central-only grain boundary selection. Regenerate the candidate paths.');
 verifyCentralScope(scope,r,model.bounds,pbc);
 const positions=r.map(p=>p.map((q,i)=>{
   if(pbc[i])return wrap(q,lo[i],L[i]);
   if(q<lo[i]||q>=hi[i])fail('A trial image crosses a free cell face.');
   return q;
 }));
 for(let i=1;i<r.length;i++)for(let d=0;d<3;d++)if(pbc[d]&&Math.abs(r[i][d]-r[i-1][d])>=L[d]/2-1e-9)
   fail('This image spacing is ambiguous across a periodic face. Increase the number of images.');
 const host=model.atoms,maxID=host[host.length-1]?.id;
 if(!Number.isSafeInteger(maxID+1)||maxID+1>2147483647)fail('No supported portable atom ID can be appended.');
 const id=maxID+1,type=model.atomicTypes+1;
 return {schema:'simsforge.diffusion-seed.v1',status:'trial_geometry_only',optimized:false,
  mechanism:'interstitial',source:model.source,origin:model.origin,parent:model.metadata.parent??null,
  source_lattice_parameter_A:model.latticeParameter,pbc:[...pbc],lammps_boundary:[...model.boundary],
  bounds:{lo:[...lo],hi:[...hi]},units:'angstrom',number_of_host_atoms:host.length,number_of_images:positions.length,
  atom_types:[...Object.entries(model.masses).map(([i,s])=>({type:Number(i),...s})),{type,mass:probes[el],element:el}],
  path_id:path.id,family:path.family,region:path.region,note:path.note??null,probe:{id,type,element:el},
  ...(scope?{grain_boundary_scope:structuredClone(scope)}:{}),
  waypoints_unwrapped_A:path.waypoints_A,site_sequence:path.siteSequence??null,
  image_positions_unwrapped_A:r,image_positions_wrapped_A:positions,
  geometric_clearance_A:finite(path.clearance_A)?path.clearance_A:null,
  waypoint_note:'Images trace a piecewise-linear seed. Host atom IDs, positions, and chemistry are identical across output replicas. No endpoint has been relaxed.'};
}
function makeNEBProject(model,paths,opts,id){
 if(!Array.isArray(paths)||!paths.length)fail('Select at least one route.');
 const first=encode(model,paths[0],opts);
 const seed=JSON.parse(first.find(([name])=>name==='path.json')[1]);
 const manifests=[seed,...paths.slice(1).map(path=>{
  try{return seedManifest(model,path,opts)}
  catch(error){fail(String(path.id??path.family??'Route')+': '+error.message)}
 })];
 if(new Set(manifests.map(s=>s.path_id)).size!==manifests.length)fail('The selected routes do not have unique path IDs.');
 const metadata={count:seed.number_of_host_atoms+1,pbc:seed.pbc,lammps_boundary:seed.lammps_boundary,
   parent:seed.parent,diffusion_seed:seed,geometry:seed.region==='grain-boundary'?'bicrystal':null};
 const origin=manifests.length>1?manifests.length+' selected paths':seed.family+' · '+seed.path_id;
 return {schema_version:1,id,data:new File([first.find(([name])=>name==='configuration/start.data')[1]],'diffusion-seed.data'),
  metadata,configuration_origin:'diffusionLab · '+origin,...(manifests.length>1?{nebPaths:manifests}:{})};
}
function encode(model,path,opts={}){
 const manifest=seedManifest(model,path,opts);
 const {lo,hi}=manifest.bounds, {element:el,id,type}=manifest.probe, host=model.atoms;
 const positions=manifest.image_positions_wrapped_A;
 const lines=['DiffusionLab trial starting image (metal units; unrelaxed)','',
  (host.length+1)+' atoms',type+' atom types','',
  ...axes.map((k,i)=>[lo[i],hi[i],k+'lo',k+'hi'].join(' ')), '', 'Masses',''];
 for(let i=1;i<type;i++){
  const a=model.masses[i];lines.push(i+' '+clean(a.mass)+(a.element?' # '+a.element:''));
 }
 lines.push(type+' '+probes[el]+' # '+el,'','Atoms # atomic','');
 for(const p of host)lines.push([p.id,p.type,p.x,p.y,p.z].map(clean).join(' '));
 lines.push([id,type,...positions[0]].map(clean).join(' '),'');
 const deck=['# Example only. Supply your potential, relax endpoints, and replace the endpoint coordinates.',
  '# Run from this folder with one replica per partition (see README).',
  'units metal','atom_style atomic','atom_modify map yes','boundary '+model.boundary.join(' '),
  'read_data configuration/start.data','include potential.in','variable seedImage world '+positions.map((_,i)=>i).join(' '),
  'min_style fire','timestep 0.001','fix band all neb 1.0',
  'neb 0.0 1.0e-5 1000 1000 20 each seeds/image_'+String.fromCharCode(36)+'{seedImage}.coords',''].join('\n');
 const text=['# diffusionLab trial diffusion seeds','','Family: '+String(path.family),'Probe: '+el,
  'Status: unrelaxed coordinates only, not a minimum-energy path and not a migration barrier.','',
  ...(manifest.grain_boundary_scope?['Central interface seeds only; paths do not cross the periodic y seam. This is not a constraint on subsequent relaxation.','']:[]),
  'configuration/start.data is the common host and first probe position (stable probe atom ID '+id+').',
  'seeds/image_N.coords uses the LAMMPS neb each coordinate format, one probe coordinate per replica; the host is unchanged.',
  'path.json records the units, atom types, periodic flags, exact waypoints, and both continuous and wrapped probe positions.','',
  'To run a physical NEB, supply a validated potential.in for all '+type+' atom types (the last type is the probe even if it duplicates a host element), independently relax both endpoints, and reseed the images if relaxation moves those sites. Keep the same box, IDs, and chemistry for every replica.',
  'neb.in.example shows how to read the explicit seeds so that LAMMPS does not replace a bent trial path with straight endpoint interpolation. Review it, rename it to neb.in, add your potential and endpoint updates, then run with MPI-enabled LAMMPS with its REPLICA package:',
  '', '    mpirun -np '+positions.length+' lmp -partition '+positions.length+'x1 -in neb.in', '',
  'The example uses all atoms in the band and illustrative spring/timestep/minimizer settings; converge image count, cell size, endpoint relaxation and optimizer settings for the real system.',
  'See [LAMMPS NEB documentation](https://docs.lammps.org/neb.html).',''].join('\n');
 return [['README.md',text],['configuration/start.data',lines.join('\n')],['path.json',JSON.stringify(manifest,null,2)+'\n'],
  ...positions.map((p,i)=>['seeds/image_'+i+'.coords','1\n'+[id,...p].map(clean).join(' ')+'\n']),['neb.in.example',deck]];
}
async function bundle(model,path,opts){
 const pkg=node?require('../src/package'):root.DLPackage;
 if(!pkg?.zip)fail('The export packager did not load.');
 return pkg.zip(encode(model,path,opts));
}
const api=Object.freeze({parse,readProject,generate,interpolate,verifyCentralScope,encode,bundle,makeNEBProject,probes});
root.DiffusionIO=api;
if(node)module.exports=api;
})(globalThis);
