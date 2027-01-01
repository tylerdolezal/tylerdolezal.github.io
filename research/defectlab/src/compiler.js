/* Static template compiler. No simulation is executed in the browser. */
(function(root){
'use strict';
function requireThat(ok,msg){if(!ok)throw Error(msg)}
function substitute(text,values){const result=text.replace(/\{\{([A-Z0-9_]+)\}\}/g,(_,k)=>{requireThat(Object.hasOwn(values,k),'Missing template value '+k);return String(values[k])});requireThat(!/\{\{|\}\}/.test(result),'Unresolved template marker');return result;}
const numeric=(v,label,min=0,integer=false)=>{requireThat(typeof v==='number'&&Number.isFinite(v)&&v>=min&&(!integer||Number.isSafeInteger(v)), 'Invalid '+label);return v};
// Only periodic orthogonal axes can be pressure-controlled. Legacy scalar pressure
// retains isotropic PPP behavior; mixed cells default to independent axes.
const pressureAxes=['x','y','z'];
function nptSettings(s,b){
 requireThat(Array.isArray(b)&&b.length===3&&b.every(x=>['p','m','s','f'].includes(x)),'Confirm boundary conditions before selecting NPT');
 const periodic=pressureAxes.filter((x,i)=>b[i]==='p');
 requireThat(periodic.length,'NPT requires at least one periodic axis');
 const selected=s.pressure_axes??periodic;
 requireThat(Array.isArray(selected)&&selected.length&&new Set(selected).size===selected.length&&selected.every(x=>periodic.includes(x)),'NPT requires at least one selected periodic axis; nonperiodic axes cannot be barostatted');
 const axes=pressureAxes.filter(x=>selected.includes(x));
 const targets=Object.fromEntries(axes.map(x=>[x,s.pressure_by_axis?.[x]??s.pressure]));
 requireThat(axes.every(x=>typeof targets[x]==='number'&&Number.isFinite(targets[x])),'Invalid NPT target pressure (bar)');
 const damping=numeric(s.pdamp,'barostat damping',Number.MIN_VALUE);
 const couple=s.pressure_couple??(axes.length===3?'xyz':'none');
 requireThat(['none','xy','xz','yz','xyz'].includes(couple)&&(couple==='none'||[...couple].every(x=>axes.includes(x))),'NPT coupling requires all coupled axes to be selected and periodic');
 requireThat(couple==='none'||[...couple].every(x=>targets[x]===targets[couple[0]]),'Coupled NPT axes must have identical target pressures');
 const parameters=couple==='xyz'?'iso '+targets.x+' '+targets.x+' '+damping:axes.map(x=>x+' '+targets[x]+' '+targets[x]+' '+damping).join(' ')+' couple '+couple;
 return {axes,targets,couple,parameters};
}
const mcKinds=new Set(['canonical_swap','fixed_site_gcmc','sgc_transmute','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc']);
const mcNumber=(v,name,min,max)=>{numeric(v,name,min,true);requireThat(v<=max,name+' exceeds '+max);return v};
function mcAtoms(text){
 const atoms=new Map(),bounds={};
 const atomTypes=Number(text.match(/^\s*(\d+)\s+atom types\s*$/m)?.[1]);
 const n=Number(text.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]);
 let reading=false;
 for(const raw of text.split(/\r?\n/).slice(1)){
  const line=raw.split('#')[0].trim();if(!line)continue;
  const m=line.match(/^(\S+)\s+(\S+)\s+([xyz])lo\s+\3hi$/);
  if(m)bounds[m[3]]=m.slice(1,3).map(Number);
  if(line==='Atoms'){reading=true;continue;}
  if(!reading)continue;if(/^[A-Za-z]/.test(line))break;
  const [id,type,...xyz]=line.split(/\s+/).map(Number);
  requireThat(Number.isSafeInteger(id)&&id>0&&!atoms.has(id)&&Number.isSafeInteger(type)&&type>=1&&type<=atomTypes&&[3,6].includes(xyz.length)&&xyz.every(Number.isFinite),'Invalid atomic data for Monte Carlo.');
  atoms.set(id,{type,position:xyz.slice(0,3)});
 }
 requireThat(Number.isSafeInteger(n)&&atoms.size===n&&pressureAxes.every(k=>bounds[k]?.every(Number.isFinite)&&bounds[k][1]>bounds[k][0]),'MC requires a valid orthogonal atomic structure.');
 return {atoms,atomTypes,lo:pressureAxes.map(k=>bounds[k][0]),hi:pressureAxes.map(k=>bounds[k][1])};
}
function mcCatalog(m,input,ix,metadata,boundary){
 const prefix='Stage '+(ix+1)+': ';
 const adsorption=m?.schema==='simsforge.adsorption-sites.v1';
 requireThat(adsorption?(m.frame==='slab-normal-z'&&m.pbc?.join(',')==='true,true,false'&&boundary.join(' ')==='p p f'):(m?.schema==='simsforge.interstitial-sites.v1'&&m.frame==='gb-normal-y-depth-z'&&m.pbc?.length===3&&m.pbc.every(x=>x===true)&&boundary.every(x=>x==='p')),prefix+'use a matching polyLab (p p p) or slabLab (p p f) site catalog.');
 if(adsorption)requireThat(Array.isArray(m.host_reference)&&m.sites?.every(s=>['upper','lower'].includes(s.side)&&typeof s.kind==='string'),prefix+'surface catalog must contain original host coordinates and face/site labels. Regenerate it in slabLab.');
 const {atoms,lo,hi}=input;const near=(a,b)=>Number.isFinite(a)&&Math.abs(a-b)<=1e-7;
 requireThat(m.host_atom_count===atoms.size&&m.host_id_max===atoms.size&&[...atoms.keys()].every(k=>k<=atoms.size),
    prefix+'site catalog requires the same host count and contiguous original IDs.');
 requireThat(m.bounds?.lo?.length===3&&m.bounds?.hi?.length===3&&lo.every((x,i)=>near(x,m.bounds.lo[i])&&near(hi[i],m.bounds.hi[i])),
    prefix+'site catalog box does not match the imported structure.');
 requireThat(Array.isArray(m.sites)&&m.sites.length>0&&m.sites.length<=24000&&
   new Set(m.sites.map(x=>x?.id)).size===m.sites.length&&m.sites.every(x=>typeof x?.id==='string'&&/^[a-zA-Z0-9_.-]{1,72}$/.test(x.id)&&x.occupancy===null&&
      Array.isArray(x.position_A)&&x.position_A.length===3&&x.position_A.every((v,i)=>Number.isFinite(v)&&v>=lo[i]&&v<hi[i])),prefix+'invalid, occupied, duplicate, or out-of-box site catalog.');
 if(m.host_reference!=null){
  const r=m.host_reference;
  requireThat(Array.isArray(r)&&r.length===atoms.size&&new Set(r.map(row=>row?.[0])).size===atoms.size&&r.every(row=>{
   if(!Array.isArray(row)||row.length!==4||!atoms.has(row[0]))return false;
   return atoms.get(row[0]).position.every((v,i)=>{
    let delta=v-row[i+1],len=hi[i]-lo[i];if(m.pbc[i])delta-=len*Math.round(delta/len);return near(0,delta);
   });
  }),prefix+'catalog host positions do not match the imported structure; rescan that exact snapshot.');
 }
 const scope=root.SimsForgeGBScope??(typeof module==='object'&&module.exports?require('./gb-scope.js'):null);
 if(m?.search?.ignore_pbc_gb===true||metadata?.polylab?.ignore_pbc_gb===true){
  requireThat(scope,prefix+'reload Simulation Designer before using a scoped catalog.');
  const error=scope.catalogError(m,metadata);requireThat(!error,prefix+error);
 }
 return m;
}
async function buildMC(p,d,b,dataText){
 const indexes=d.protocol.map((x,i)=>mcKinds.has(x.kind)?i:-1).filter(i=>i>=0);
 if(!indexes.length)return null;
 requireThat(!p.quickStart,'Python MC steps are available in Custom Build only.');
 const slab=p.mcSiteManifest?.schema==='simsforge.adsorption-sites.v1';
 const gcKinds=new Set(['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc']);
 const singleSurface=slab&&b.join(' ')==='p p f'&&d.protocol.length===1&&gcKinds.has(d.protocol[0].kind);
 requireThat(!p.metadata?.mechanical?.enabled&&(b.every(v=>v==='p')&&!(p.metadata?.frozen_atom_ids?.length)||singleSurface&&(!(p.metadata?.frozen_atom_ids?.length)||d.protocol[0].kind==='fixed_site_gcmc')),
  'Use a periodic atomic cell without fixed groups, or one fixed-site GC stage on a p p f slab. Surface hybrids require zero preassigned frozen layers.');

 const input=mcAtoms(dataText);
 const occupied=new Set([...input.atoms.values()].map(x=>x.type));
 const specs=new Map();let catalog=null,reservedInterstitial=null;
 const mapping=d.potential?.manual?.atom_type_mapping??{};
 const labelOf=(n)=>{const v=Array.isArray(mapping)?mapping[n-1]:mapping[n];return typeof v==='string'?v:v?.element;};
 for(const i of indexes){
   const s=d.protocol[i],id=String(i+1).padStart(3,'0'),label='Stage '+(i+1)+': ';
   requireThat(s.tokens==null||Array.isArray(s.tokens)&&s.tokens.length===0,label+'Monte Carlo writes its own trial log and summaries.');
   const spec={id,kind:s.kind,attempts:mcNumber(s.attempts,label+'MC attempts',1,2000000),
       temperature_K:numeric(s.temperature_K,label+'MC temperature',Number.MIN_VALUE),seed:mcNumber(s.seed,label+'MC seed',1,2147483647)};
   spec.trace_format=s.trace_format??'scientific';
   requireThat(['scientific','gzip','csv'].includes(spec.trace_format),label+'invalid MC retention format');
   requireThat(s.checkpoint_end==null||typeof s.checkpoint_end==='boolean',label+'invalid end checkpoint setting');
   spec.checkpoint_end=s.checkpoint_end??(spec.trace_format!=='scientific');
   spec.observables_every=mcNumber(s.observables_every??100,label+'observable interval',0,2000000);
   if(s.snapshot_every!=null)spec.snapshot_every=mcNumber(s.snapshot_every,label+'snapshot interval',0,2000000);
   requireThat(spec.temperature_K>=0.01&&spec.temperature_K<=1e6,label+'MC temperature must be 0.01–1,000,000 K.');
   if(p.metadata?.interstitials?.schema==='simsforge.crystal-interstitials.v1'){
    requireThat(s.kind!=='canonical_swap'||s.site_permissions,label+'reselect lattice permissions for the decorated crystal.');
    requireThat(!['hybrid_c_sgc','hybrid_c_sgc_gcmc','hybrid_c_gcmc','fixed_site_gcmc','hybrid_sgc_gcmc'].includes(s.kind),label+'combined occupied-site workflows are not yet validated.');
    if(s.kind==='sgc_transmute'){
     const intTypes=Object.values(p.metadata.interstitials.sublattices).flatMap(f=>Object.values(f.species_type_ids??{}));
     requireThat(!(s.active_types??[]).some(t=>intTypes.includes(t)),label+'interstitial species cannot enter the substitutional SGC pool.');
    }
   }
   const combined=['hybrid_c_sgc','hybrid_c_sgc_gcmc'].includes(s.kind);
   const hybrid=['hybrid_sgc_gcmc','hybrid_c_sgc_gcmc'].includes(s.kind);
   if(s.kind==='canonical_swap'&&s.site_permissions){
    const pms=s.site_permissions,info=p.metadata?.interstitials,decorated=info?.schema==='simsforge.crystal-interstitials.v1';
    requireThat(['host','oct','tet'].every(f=>Array.isArray(pms[f])&&new Set(pms[f]).size===pms[f].length&&pms[f].every(t=>Number.isSafeInteger(t)&&t>=1&&t<=input.atomTypes)),label+'invalid site permissions.');
    requireThat(!decorated||i===0&&info.grid&&p.metadata.count===input.atoms.size,label+'regenerate the original decorated crystal and place MC first.');
    requireThat(decorated||!pms.oct.length&&!pms.tet.length,label+'interstitial site metadata required.');
    requireThat(!decorated||!d.protocol.slice(i+1).some(t=>mcKinds.has(t.kind)),label+'additional MC stages on a relocated site catalog are not yet supported.');
    const n=decorated?info.host_atom_count:input.atoms.size;
    requireThat(Number.isSafeInteger(n)&&n>0&&n<=input.atoms.size&&[...input.atoms.keys()].every(k=>k<=input.atoms.size),label+'site-aware canonical requires original contiguous IDs.');
    const hostTypes=[...new Set([...input.atoms].filter(([id,a])=>id<=n&&pms.host.includes(a.type)).map(([,a])=>a.type))];
    const assigned=decorated?Object.fromEntries(['oct','tet'].map(f=>[f,info.sublattices[f].site_indices??{}])):{};
    const mobile=decorated&&['oct','tet'].some(f=>Object.keys(assigned[f]).some(id=>pms[f].includes(input.atoms.get(Number(id))?.type)));
    requireThat(hostTypes.length>=2||mobile,label+'no eligible canonical moves.');
    const share=s.interstitial_move_fraction??.5;
    requireThat(Number.isFinite(share)&&share>=0&&share<=1&&(!(hostTypes.length>=2&&mobile)||share>0&&share<1),label+'invalid interstitial move fraction.');
    spec.swap_types=[...new Set([...hostTypes,...pms.oct,...pms.tet])];
    spec.site_canonical={schema:'simsforge.site-canonical.v1',host_atom_count:n,permissions:pms,grid:decorated?info.grid:null,occupied:assigned,interstitial_move_fraction:share};
   }else if(s.kind==='canonical_swap'||s.kind==='hybrid_c_gcmc'||combined){
    requireThat(Array.isArray(s.swap_types)&&s.swap_types.length===2&&s.swap_types[0]!==s.swap_types[1]&&s.swap_types.every(t=>Number.isSafeInteger(t)&&occupied.has(t)),label+'choose two different populated atom types.');
    spec.swap_types=s.swap_types.slice();
    requireThat(!s.swap_types.includes(reservedInterstitial),label+'exclude reserved interstitial from swaps.');
    if(s.kind==='hybrid_c_gcmc'){requireThat(!s.swap_types.includes(s.interstitial_type)&&!s.swap_types.map(labelOf).includes(labelOf(s.interstitial_type)),label+'exclude GC element from swaps.');requireThat(Number.isFinite(s.gc_move_fraction)&&s.gc_move_fraction>0&&s.gc_move_fraction<1,label+'invalid GC fraction.');spec.gc_move_fraction=s.gc_move_fraction;}
   }
   if(s.kind==='sgc_transmute'||hybrid||combined){
    const types=s.active_types;
    requireThat(Array.isArray(types)&&types.length>=2&&new Set(types).size===types.length&&
      types.every(t=>Number.isSafeInteger(t)&&t>=1&&t<=input.atomTypes),
      label+'select at least two distinct atom types declared in the imported structure.');
    requireThat(types.some(t=>occupied.has(t)),label+'at least one participating type must have an atom in the initial host.');
    requireThat(!types.includes(reservedInterstitial),label+'the preceding GCMC interstitial type is not a substitutional species.');
    const elements=types.map(labelOf);
    requireThat(elements.every(e=>/^[A-Z][a-z]?$/.test(e??''))&&new Set(elements).size===types.length,
      label+'each participating type must map to a distinct element in the potential.');
    if(hybrid){
      requireThat(!types.includes(s.interstitial_type)&&!elements.includes(labelOf(s.interstitial_type)),
        label+'the GCMC interstitial element must be excluded from the substitutional pool.');
      requireThat(typeof s.gc_move_fraction==='number'&&Number.isFinite(s.gc_move_fraction)&&s.gc_move_fraction>0&&s.gc_move_fraction<1,
        label+'the fraction of fixed-site GCMC attempts must be strictly between 0 and 1.');
      spec.gc_move_fraction=s.gc_move_fraction;
    }
    const ref=s.reference_type,mu=s.delta_mu_eV;
    requireThat(types.includes(ref),label+'choose one selected type as the chemical potential reference.');
    requireThat(mu&&typeof mu==='object'&&!Array.isArray(mu)&&Object.keys(mu).length===types.length&&
      types.every(t=>Object.hasOwn(mu,t)&&typeof mu[t]==='number'&&Number.isFinite(mu[t]))&&mu[ref]===0,
      label+'supply finite relative chemical potentials for every selected type, with reference exactly 0 eV.');
    const field=types.map(t=>mu[t]);
    requireThat(Number.isFinite(Math.max(...field)-Math.min(...field)),label+'chemical potential differences must be finite.');
    spec.active_types=types.slice();
    spec.reference_type=ref;
    spec.delta_mu_eV=Object.fromEntries(types.map(t=>[t,mu[t]]));
   }
   if(combined){requireThat(s.swap_types.every(t=>spec.active_types.includes(t)),label+'swap species must belong to the SGC pool.');requireThat(Number.isFinite(s.swap_move_fraction)&&s.swap_move_fraction>0&&s.swap_move_fraction<1,label+'invalid swap fraction.');spec.swap_move_fraction=s.swap_move_fraction;}
   if(s.kind==='fixed_site_gcmc'||hybrid||s.kind==='hybrid_c_gcmc'){
    requireThat(i===0&&!catalog,label+'fixed-site GCMC must be first and can appear only once; import the host snapshot used to find sites.');
    requireThat(Number.isSafeInteger(s.interstitial_type)&&s.interstitial_type>0&&s.interstitial_type<=input.atomTypes&&!occupied.has(s.interstitial_type),label+'reserve an unused atom type in the structure and map it to the interstitial element.');
    const gcControls=root.SimsForgeMCControls??(typeof module==='object'&&module.exports?require('../simulation/mc-controls.js'):null);
    requireThat(gcControls,label+'reload the GC controls.');
    Object.assign(spec,gcControls.gcSettings(s,p.metadata,Array.from({length:input.atomTypes},(_,j)=>labelOf(j+1)),{totalStages:d.protocol.length}));
    const manifest=mcCatalog(p.mcSiteManifest,input,i,p.metadata,b);
    if(manifest.schema==='simsforge.adsorption-sites.v1'&&manifest.host_data_sha256){
      const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',await p.data.arrayBuffer())),v=>v.toString(16).padStart(2,'0')).join('');
      requireThat(hash===manifest.host_data_sha256,label+'surface catalog fingerprint differs from structure.data; export both from the same slab.');
    }
    if(hybrid||s.kind==='hybrid_c_gcmc')requireThat(Array.isArray(manifest.host_reference),label+'hybrid SGC/GCMC requires a site catalog with reference coordinates for this exact host.');
    requireThat(/^[A-Z][a-z]?$/.test(labelOf(s.interstitial_type)??''),label+'map the reserved type to an element in the potential.');
    if(manifest.element&&occupied.size===1){
      const hostType=[...occupied][0];
      if(labelOf(hostType))requireThat(labelOf(hostType)===manifest.element,label+'catalog host element and potential map differ.');
    }
    catalog=manifest;reservedInterstitial=s.interstitial_type;
    Object.assign(spec,{interstitial_type:s.interstitial_type,site_manifest:'sims_file/mc_sites.json',site_catalog_schema:manifest.schema});
    if(manifest.search?.ignore_pbc_gb===true)spec.ignore_pbc_gb=true;
    if(s.exclusion_A!=null)spec.exclusion_A=numeric(s.exclusion_A,label+'site exclusion distance');
   }
   const participating=[...new Set([...(spec.active_types??[]),...(spec.swap_types??[]),...(spec.interstitial_type?[spec.interstitial_type]:[])])];
   spec.element_by_type=Object.fromEntries(participating.map(t=>[t,labelOf(t)]));
   specs.set(i,spec);
 }
 return {specs,catalog};
}
async function compile(p,load){const d=p?.design;requireThat(d&&p.data,'No completed simulation design.');if(d.backend){const registry=root.SFBackend??(typeof module!=='undefined'?require('./backend-registry.js'):null);requireThat(registry,'Reload to load backend registry.');registry.legacySpec(d);}const files={};const render=async(name,values)=>substitute(await load(name+'_template.in'),values);const b=d.structure.boundary;requireThat(Array.isArray(b)&&b.length===3&&b.every(x=>['p','f','s','m'].includes(x)),'Unsupported boundary conditions');requireThat(d.structure.atom_style==='atomic','Only atomic atom style is supported');files['initialize.in']=await render('initialize',{BOUNDARY:b.join(' ')});
const m=d.potential.manual, names=m.files, actual=p.potentialFiles||[];requireThat(Array.isArray(names)&&names.length&&new Set(names).size===names.length&&names.every(n=>/^[A-Za-z0-9_.+-]+$/.test(n)&&!['.','..'].includes(n)&&actual.some(f=>f.name===n&&f.size>0))&&actual.length===names.length,'Missing or unsafe potential files');requireThat(['eam','eam/alloy','eam/fs','adp','meam','pace'].includes(m.pair_style),'Unsupported pair style');const ace=root.SFACE??(typeof module==='object'&&module.exports?require('./ace.js'):null);
const dataText=await p.data.text();
await ace.verifyProjectMapping(p,dataText);
const lines=d.potential.commands?.trim().split(/\r?\n/)||[];requireThat(lines[0]==='pair_style '+m.pair_style&&lines.length>1,'Invalid potential commands');const used=new Set();files['potential.mod']=lines.map((line,i)=>{if(!i)return line;const tokens=line.trim().split(/\s+/);requireThat(tokens[0]==='pair_coeff'&&tokens.every(t=>/^[A-Za-z0-9_.*+-]+$/.test(t)),'Invalid pair coefficient command');return tokens.map(t=>{if(names.includes(t)){used.add(t);return 'potentials/'+t}return t}).join(' ')}).join('\n')+'\n';requireThat(names.every(n=>used.has(n)),'Unused potential file');
requireThat(Array.isArray(d.protocol)&&d.protocol.length,'Empty protocol');let initialized=false;if(d.protocol.some(s=>s.kind==='neb')){
 requireThat(d.protocol.length===1,'Climbing-image NEB must be the only stage in its standalone replica job.');
 const neb=root.SFNEB??(typeof module!=='undefined'?require('./neb'):null);
 requireThat(neb,'Reload Simulation Designer to load the NEB compiler.');
 delete files['initialize.in'];
 return {...files,...neb.buildBatch({stage:d.protocol[0],seed:p.metadata?.diffusion_seed,structure:d.structure,
  dataText,parsed:mcAtoms(dataText),boundary:b,guided:!!p.quickStart},p.nebPaths)};
}
const pureSurfaceGC=p.mcSiteManifest?.schema==='simsforge.adsorption-sites.v1'&&d.protocol.length===1&&d.protocol[0].kind==='fixed_site_gcmc'&&b.join(' ')==='p p f';
const fixed=pureSurfaceGC?[]:(p.metadata?.frozen_atom_ids??[]);requireThat(Array.isArray(fixed),'Invalid frozen atom IDs');requireThat(!(fixed.length&&p.metadata?.mechanical?.enabled),'Frozen end caps cannot be combined with automatic shear grips');if(fixed.length){const count=Number(dataText.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]);requireThat(Number.isSafeInteger(count)&&fixed.length<count&&new Set(fixed).size===fixed.length&&fixed.every(x=>Number.isSafeInteger(x)&&x>0&&x<=count),'Invalid frozen atom IDs');requireThat(b[2]!=='p','Frozen slab requires nonperiodic z');const ids=[...fixed].sort((a,b)=>a-b),ranges=[];for(let i=0;i<ids.length;){let j=i;while(j+1<ids.length&&ids[j+1]===ids[j]+1)j++;ranges.push(i===j?String(ids[i]):ids[i]+':'+ids[j]);i=j+1;}files['initialize.in']+='\ngroup dl_frozen empty\n';for(let i=0;i<ranges.length;i+=100)files['initialize.in']+='group dl_frozen id '+ranges.slice(i,i+100).join(' ')+'\n';files['initialize.in']+='group dl_mobile subtract all dl_frozen\nvelocity dl_frozen set 0 0 0\nfix dl_hold dl_frozen setforce 0 0 0\ncompute dl_mobile_temp dl_mobile temp\nthermo_modify temp dl_mobile_temp\n';}const hasVelocities=/^\s*Velocities\s*(?:#.*)?$/m.test(dataText);const includes=[];
const mc=await buildMC(p,d,b,dataText), planStages=[];
let velocityResetAfterMC=false;
const mechanical=p.metadata?.mechanical;
if(p.metadata?.defect&&b[0]==='p'){requireThat(p.metadata.defect.periodic_x_initialization==='singly periodic analytic seed v1'&&p.metadata.pbc?.[0]===true,'Regenerate dislocation geometry with periodic x initialization before compiling.');}
if(mechanical?.enabled){
 const count=Number(dataText.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]);
 requireThat(mechanical.schema_version===1&&mechanical.mode==='boundary_driven_shear','Unsupported mechanical boundary metadata');
 requireThat(['p m p','m m p'].includes(b.join(' ')),'Automatic shear grips require p m p or m m p boundaries from Defect Geometry');
 requireThat(!fixed.length&&!mechanical.frozen_end_caps,'Frozen end caps cannot be combined with automatic shear grips');
 requireThat(Number.isSafeInteger(count)&&p.metadata.count===count&&count===d.structure.atom_count,'Mechanical metadata atom count does not match the configuration');
 const lower=mechanical.lower_atom_ids,upper=mechanical.upper_atom_ids;
 requireThat(Array.isArray(lower)&&Array.isArray(upper)&&lower.length&&upper.length,'Empty or invalid loading grip');
 const ids=[...lower,...upper],unique=new Set(ids);
 requireThat(ids.length<count&&unique.size===ids.length&&ids.every(id=>Number.isSafeInteger(id)&&id>0&&id<=count),'Invalid or overlapping loading-grip atom IDs');
 requireThat(mechanical.lower_atom_count===lower.length&&mechanical.upper_atom_count===upper.length&&mechanical.mobile_atom_count===count-ids.length,'Mechanical group counts do not match their IDs');
 requireThat(['xy','yz'].includes(mechanical.shear_component)&&[-1,1].includes(mechanical.shear_sign_for_positive_x),'Invalid signed loading geometry');
 const lines=['# Prepared material groups. No forces, displacement or frozen constraints are applied.'];
 function group(name,values){
  const sorted=values.slice().sort((a,b)=>a-b),ranges=[];
  for(let i=0;i<sorted.length;){let j=i;while(j+1<sorted.length&&sorted[j+1]===sorted[j]+1)j++;ranges.push(i===j?String(sorted[i]):sorted[i]+':'+sorted[j]);i=j+1;}
  lines.push('group '+name+' empty');for(let i=0;i<ranges.length;i+=100)lines.push('group '+name+' id '+ranges.slice(i,i+100).join(' '));
 }
 group('dl_lower',lower);group('dl_upper',upper);
 lines.push('group dl_grips union dl_lower dl_upper','group dl_mobile subtract all dl_grips');
 files['mechanical_groups.in']=lines.join('\n')+'\n';
 includes.push('include sims_file/mechanical_groups.in');
}
for(const [i,s] of d.protocol.entries()){
 if(mc?.specs.has(i)){
  const spec=mc.specs.get(i);planStages.push(spec);velocityResetAfterMC=true;
  // The last MC stage's coordinates are identical to postprocess final.data.
  if(spec.trace_format==='scientific'&&i===d.protocol.length-1)spec.final_structure_only=true;
  files['mc_checkpoint_'+spec.id+'.in']=(spec.final_structure_only?'# Final structure is written once by postprocess.in\n':'write_data results/mc_'+spec.id+'/end.data nocoeff\n')+(spec.checkpoint_end?'write_restart results/mc_'+spec.id+'/end.restart\n':'');
  continue;
 }
 const id=String(i+1).padStart(3,'0');const label='Stage '+(i+1)+': ';let kind,values={STAGE_ID:id};if(s.kind==='minimization'){kind='minimize';requireThat(['cg','fire','sd'].includes(s.algorithm),label+'unsupported minimizer');Object.assign(values,{ALGORITHM:s.algorithm,ETOL:numeric(s.etol,label+'energy tolerance'),FTOL:numeric(s.ftol,label+'force tolerance'),ITERATIONS:numeric(s.iterations,label+'iterations',1,true),EVALUATIONS:numeric(s.evaluations,label+'evaluations',1,true)});}else{requireThat(['equilibration','annealing','relaxation','dynamics','loading'].includes(s.kind),label+'unsupported stage');requireThat(['NVE','NVT','NPT','Langevin'].includes(s.ensemble),label+'unsupported ensemble');kind=s.ensemble.toLowerCase();if(s.kind==='loading'){requireThat(mechanical?.enabled&&['p m p','m m p'].includes(b.join(' '))&&!fixed.length,label+'loading requires prepared p m p or m m p shear grips');requireThat(['stress','strain'].includes(s.mode)&&s.ensemble==='NVT',label+'loading requires stress or strain control with NVT mobile thermostat');kind='mechanical_'+s.mode;}requireThat(kind!=='npt'||!fixed.length,label+'NPT with frozen end caps is not supported');requireThat(s.kind!=='annealing'||kind!=='nve',label+'annealing requires a thermostat');const dt=numeric(s.dt,label+'timestep',Number.MIN_VALUE)/1000;const steps=Math.round(numeric(s.duration,label+'duration',Number.MIN_VALUE)/dt);numeric(steps,label+'steps',1,true);let init='';if(!initialized||velocityResetAfterMC){if(!hasVelocities||velocityResetAfterMC){const temp=numeric(s.temp,label+'initial velocity temperature',Number.MIN_VALUE);const seed=4928459+(velocityResetAfterMC?i:0);init=`velocity ${fixed.length?'dl_mobile':'all'} create ${temp} ${seed} mom yes rot no dist gaussian${velocityResetAfterMC?' loop geom':''}`;}initialized=true;velocityResetAfterMC=false;}Object.assign(values,{DT:dt,STEPS:steps,VELOCITY_INIT:init});if(kind!=='nve')Object.assign(values,{T0:numeric(s.temp,label+'temperature',Number.MIN_VALUE),T1:numeric((s.kind==='annealing'||kind==='langevin')?s.endTemp:s.temp,label+'final temperature',Number.MIN_VALUE),DAMP:numeric(s.damping,label+'damping',Number.MIN_VALUE)});if(kind==='langevin'){requireThat(typeof s.zeroRandom==='boolean',label+'invalid zero random force setting');const seed=numeric(s.seed,label+'random seed',1,true);requireThat(seed<=900000000,label+'random seed exceeds supported range');Object.assign(values,{SEED:seed,ZERO:s.zeroRandom?'yes':'no',GROUP:fixed.length?'dl_mobile':'all'});}if(s.kind==='loading'){const sign=mechanical.shear_sign_for_positive_x;const axis=mechanical.shear_component==='xy'?0:2;numeric(mechanical.nominal_face_area_A2,label+'grip area',Number.MIN_VALUE);const H=numeric(mechanical.centroid_separation_A,label+'grip separation',Number.MIN_VALUE);const vec=(v,other)=>[0,1,2].map(j=>j===axis?v:other).join(' ');if(s.mode==='stress'){const traction=sign*numeric(s.stress,label+'stress',Number.MIN_VALUE)*6.241509074e-6;
 const area=b[0]==='p'?'lx*lz':'(bound(all,xmax)-bound(all,xmin))*lz';
 const force=(t,group)=>'$('+t+'*v_dl_loadarea/count('+group+'):%.16g)';
 Object.assign(values,{AREA:area,UPPER:vec(force(traction,'dl_upper'),0),LOWER:vec(force(-traction,'dl_lower'),0)});}else{const v=sign*numeric(s.rate,label+'strain rate',Number.MIN_VALUE)*1e-12*H/2;Object.assign(values,{UPPER:vec(v,0),LOWER:vec(-v,0)});}}if(kind==='npt'){try{values.PRESSURE_CONTROL=nptSettings(s,b).parameters;}catch(e){throw Error(label+e.message);}}}const prefix={minimization:'minimize',equilibration:'equilibrate',annealing:'anneal',relaxation:'relax'}[s.kind]||kind;
const stem=prefix+'_'+id;
const tokens=s.tokens??[{kind:'log',frequency:s.logEvery??100},...(s.trajectoryEvery?[{kind:'traj',frequency:s.trajectoryEvery}]:[]),{kind:'data',frequency:'End'}];
requireThat(Array.isArray(tokens)&&new Set(tokens.map(t=>t.kind)).size===tokens.length,label+'duplicate or invalid data tools');
const before=[],during=[],after=[],cleanup=[];let logging=false;
for(const t of tokens){const f=t.frequency;const v={STEM:stem,FREQUENCY:f};switch(t.kind){
case 'log':numeric(f,label+'log interval',1,true);before.push(await render('output/log',v));logging=true;break;
case 'traj':numeric(f,label+'trajectory interval',1,true);during.push(await render('output/trajectory',v));cleanup.push('undump dl_traj');break;
case 'data':requireThat(['Start','End','Both'].includes(f),label+'invalid structure timing');if(f!=='End')before.push(await render('output/structure',{STEM:stem+'_start'}));if(f!=='Start')after.push(await render('output/structure',{STEM:stem}));break;
case 'atom':requireThat(f==='End'||Number.isSafeInteger(f)&&f>0,label+'invalid atomic interval');if(f==='End'){after.push(await render('output/atomic',{STEM:stem,FREQUENCY:1}), 'run 0',await render('output/atomic_cleanup',{}));}else{during.push(await render('output/atomic',v));cleanup.push(await render('output/atomic_cleanup',{}));}break;
case 'rst':if(f==='End')after.push(await render('output/checkpoint_end',v));else{numeric(f,label+'restart interval',1,true);requireThat(s.kind!=='minimization',label+'minimization requires end checkpoint');during.push(await render('output/checkpoint',v));cleanup.push('restart 0');}break;
default:throw Error(label+'unknown data tool');}}
if(!logging)before.unshift('log results/diagnostic.log append','thermo 0');
Object.assign(values,{STAGE_NAME:stem,OUTPUT_BEFORE:before.join('\n'),DUMP_START:during.join('\n'),DUMP_END:cleanup.join('\n'),OUTPUT_AFTER:after.join('\n')});
const filename=id+'_'+kind+'.in';files[filename]=await render(kind,values);
if(s.kind==='minimization'&&s.isotropicCellRelaxation===true){
 requireThat(b.every(x=>x==='p')&&!fixed.length&&!mechanical?.enabled,label+'isotropic cell relaxation requires three periodic axes and no frozen atoms or grips.');
 requireThat(['cg','sd'].includes(s.algorithm),label+'isotropic cell relaxation requires CG or SD (not FIRE).');
 const command=/^minimize [^\n]+$/m;requireThat(command.test(files[filename]),label+'minimize command unavailable.');
 files[filename]=files[filename].replace(command,line=>'fix sf_boxrelax all box/relax iso 0.0 vmax 0.001\n'+line+'\nunfix sf_boxrelax');
}if(fixed.length&&kind!=='minimize')files[filename]=files[filename].replace(/(fix stage_\d+) all /,'$1 dl_mobile');includes.push('include sims_file/'+filename);if(mc)planStages.push({id,kind:'lammps_input',file:'sims_file/'+filename});}
files['postprocess.in']=await render('postprocess',{});
if(mc&&d.protocol.every((s,i)=>mc.specs.has(i)||s.kind==='minimization'&&!s.tokens?.some(t=>t.kind==='atom'))&&[...mc.specs.values()].every(s=>s.trace_format==='scientific')){
 // Exact final coordinates and global thermodynamics are retained. Atom-resolved
 // forces/stress are not observables for a frozen MC-only protocol.
 files['postprocess.in']=files['postprocess.in'].replace(/^compute dl_(?:pe|ke|stress) .*\n|^dump dl_final .*\n|^dump_modify dl_final .*\n|^undump dl_final\n|^uncompute dl_(?:pe|ke|stress)\n/gm,'');
}
if(mc){
 files['main.in']='# This protocol contains Python Monte Carlo; launch python3 execute.py instead.\nprint "SimsForge: run python3 execute.py for this Monte Carlo job."\nquit 1\n';
 files['mc_plan.json']=JSON.stringify({schema:'simsforge.mc-plan.v1',stages:planStages},null,2)+'\n';
 if(mc.catalog)files['mc_sites.json']=JSON.stringify(mc.catalog,null,2)+'\n';
}else files['main.in']=await render('main',{STAGE_INCLUDES:includes.join('\n')});
return files;}
root.DLCompiler={compile,substitute,nptSettings,buildMC};if(typeof module!=='undefined')module.exports=root.DLCompiler;
})(globalThis);
