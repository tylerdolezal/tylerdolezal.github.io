/* Pure-element polyLab files. Grain membership is geometric, not a LAMMPS atom type. */
(function(root){
'use strict';
const Species=root.SFSpeciesOrder??(typeof module==='object'&&module.exports?require('../src/species-order.js'):null);
const registry=typeof module==='object'&&module.exports?require('./elements'):root.PolyLabElements;
const elements=Object.freeze(Object.fromEntries(registry.symbolsByNumber.flatMap(symbol=>{
  const parents=registry.availableLattices(symbol);
  const p=parents.find(parent=>registry.option(parent,symbol)?.kind==='ambient')??parents[0];
  return p?[[symbol,registry.option(p,symbol)]]:[];
})));
const axis=['x','y','z'];
const frames=typeof module==='object'&&module.exports?require('./frame'):root.PolyLabFrame;
const presetPatterns={FCC:/^sigma(?:3-111|5-210|5-310)$/,BCC:/^bcc-sigma(?:3-112|5-210|5-310)$/,HCP:/^hcp-sigma(?:7-1230|13-0001|13-2570)$/};
const forParent=registry.forParent;
const fileToken=/^[a-zA-Z0-9-]+$/;
const asText=n=>Object.is(n,-0)?'0':String(n);
function getPreset(model,parent){
  const md=model?.metadata;
  const preset=md?.polylab?.preset_id??md?.polylab?.presetId??md?.preset_id??md?.presetId??md?.preset;
  return typeof preset==='string'&&presetPatterns[parent].test(preset)?preset:null;
}
function applyChemistry(model,element,chemistry={},seed=42){
 const alloy=Object.entries(chemistry.alloy??{}),interstitial=chemistry.interstitial??[],requested=[element,...alloy.map(x=>x[0]),...interstitial];
 if(new Set(requested).size!==requested.length||requested.some(s=>!registry.option(model.metadata.parent,s,true)))throw Error('Invalid or duplicate chemical species.');
 if(!Number.isSafeInteger(seed)||alloy.some(([,x])=>!Number.isFinite(x)||x<0)||alloy.reduce((a,[,x])=>a+x,0)>100)throw Error('Use an integer seed and substitutional fractions totaling at most 100%.');
 const species=Species.order({parent:element,substitutional:alloy.map(x=>x[0]),reserved:interstitial});
 const atoms=[...model.atoms].sort((a,b)=>a.grain-b.grain).map((a,i)=>({...a,id:i+1,species:element}));
 let state=seed>>>0;const random=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296;};
 const order=atoms.map((_,i)=>i);for(let i=order.length-1;i>0;i--){const j=Math.floor(random()*(i+1));[order[i],order[j]]=[order[j],order[i]];}
 let cursor=0,total=0;for(const [s,x] of alloy){total+=x;const end=Math.round(atoms.length*total/100);while(cursor<end)atoms[order[cursor++]].species=s;}
 return {...model,atoms,chemistry:{species,alloy:Object.fromEntries(alloy),interstitial:[...interstitial],seed}};
}
function serialize(model,element,options={}){
  const {atoms,bounds,metadata,boundaryPositions}=frames.toYNormal(model)??{};
  const parent=metadata?.parent;
  if(!Object.hasOwn(presetPatterns,parent))throw Error('Generate an FCC, BCC or HCP bicrystal before exporting.');
  element??=registry.defaults[parent];
  const material=registry.option(parent,element,model?.customElement===element);
  if(!material)throw Error('Choose a listed '+parent+' element or explicitly enable a custom prototype.');
  if(!Array.isArray(atoms)||!atoms.length||metadata?.geometry!=='bicrystal'||
     !Array.isArray(bounds?.lo)||!Array.isArray(bounds?.hi)||bounds.lo.length!==3||bounds.hi.length!==3||
     !bounds.lo.every(Number.isFinite)||!bounds.hi.every((n,i)=>Number.isFinite(n)&&n>bounds.lo[i])){
    throw Error('Generate a valid bicrystal before exporting.');
  }
  if(parent==='HCP'){
    const {lattice_parameter:a,c_over_a:ca,c_lattice_parameter:c}=metadata;
    if(![a,ca,c].every(n=>Number.isFinite(n)&&n>0)||Math.abs(c-a*ca)>1e-10*Math.max(c,a*ca)){
      throw Error('Generate HCP geometry with consistent lattice parameters a, c and c/a before exporting.');
    }
  }
  const lengths=bounds.hi.map((n,i)=>n-bounds.lo[i]);
  const pbc=metadata.pbc;
  if(!Array.isArray(pbc)||pbc.length!==3||!pbc.every(x=>x===true)&&!pbc.every(x=>x===false)){
    throw Error('The bicrystal must specify either three periodic directions or three nonperiodic directions.');
  }
  const custom=!pbc[0], midpoint=bounds.lo[1]+lengths[1]/2;
  const expectedInterfaces=custom?[midpoint]:[bounds.lo[1],midpoint];
  const near=(a,b)=>Number.isFinite(a)&&Math.abs(a-b)<=1e-10;
  if(!Array.isArray(boundaryPositions)||expectedInterfaces.length!==boundaryPositions.length||
     !expectedInterfaces.every((z,i)=>near(boundaryPositions[i],z))){
    throw Error(custom?'The custom bicrystal must include exactly one nominal midpoint interface.':
      'The bicrystal must include the periodic seam and midpoint interfaces.');
  }
  const ignorePbcGb=options.ignorePbcGb===true;
  if(ignorePbcGb&&custom)throw Error('A nonperiodic custom bicrystal has no periodic seam to ignore.');
  const halfWidth=options.voidSearchHalfWidthA;
  if(ignorePbcGb&&halfWidth!==undefined&&!(Number.isFinite(halfWidth)&&halfWidth>0))
    throw Error('Enter a positive GB half-width before exporting with Ignore PBC GB.');

  const groups=[[],[]];
  for(const atom of atoms){
    if(![1,2].includes(atom?.grain)||!axis.every((key,i)=>Number.isFinite(atom[key])&&atom[key]>=bounds.lo[i]&&atom[key]<bounds.hi[i])){
      throw Error('Invalid grain label or atom outside the exported box.');
    }
    groups[atom.grain-1].push({pos:axis.map(key=>asText(atom[key])).join(' '),species:atom.species??element});
  }
  if(groups.some(g=>!g.length))throw Error('Both grains must contain atoms.');
  const id=custom?'custom-'+parent.toLowerCase():getPreset(model,parent);
  const name='polylab-'+(id&&fileToken.test(id)?id:'bicrystal')+'-'+element;
  const benchmark=metadata.polylab?.starting_geometry?.kind==='benchmark-derived';
  const species=model.chemistry?.species??Species.order({parent:element}),composition=Object.fromEntries(species.map(s=>[s,0]));
  const lmp=[`PolyLab ${benchmark?'starting geometry':'unrelaxed'} ${parent} ${custom?'custom nonperiodic':'CSL'} bicrystal (${id??'preset'}, ${element})`,'',
    atoms.length+' atoms',species.length+' atom types','',
    ...axis.map((c,i)=>asText(bounds.lo[i])+' '+asText(bounds.hi[i])+' '+c+'lo '+c+'hi'),
    '', 'Masses','',...species.map((s,i)=>`${i+1} ${registry.option(parent,s,true).mass} # ${s}`),'','Atoms # atomic',''];
  const ext=[String(atoms.length),
    `Lattice="${asText(lengths[0])} 0 0 0 ${asText(lengths[1])} 0 0 0 ${asText(lengths[2])}" Origin="${bounds.lo.map(asText).join(' ')}" Properties=species:S:1:pos:R:3:id:I:1:grain:I:1 pbc="${pbc.map(periodic=>periodic?'T':'F').join(' ')}"`];
  let i=0;
  for(let grain=1;grain<=2;grain++){
    for(const {pos,species:s} of groups[grain-1]){
      i++;
      composition[s]++;lmp.push(`${i} ${species.indexOf(s)+1} ${pos}`);
      ext.push(`${s} ${pos} ${i} ${grain}`);
    }
  }
  const md={
    ...metadata,
    ...(ignorePbcGb?{polylab:{...metadata.polylab,ignore_pbc_gb:true,
      ...(halfWidth!==undefined?{void_search_half_width_A:halfWidth}:{})}}:{}),
    geometry:'bicrystal',parent,count:atoms.length,pbc:[...pbc],units:'angstrom',
    reference_bounds:{lo:[...bounds.lo],hi:[...bounds.hi]},
    composition,atom_types:Species.atomTypes(species),parent_element:element,species_ordering:Species.policy,chemistry:model.chemistry??null,defect_inserted:false,frozen_atom_ids:[],
    polylab_export:{
      schema_version:2,
      element_prototype:{element,lattice:parent,classification:material.kind,note:material.note,
        mass_amu:material.mass,requires_user_relaxation:true},
      status:benchmark?'requires-relaxation':'unrelaxed',
      grain_atom_ids:{1:[1,groups[0].length],2:[groups[0].length+1,atoms.length]},
      grain_atom_id_convention:'Inclusive ranges of file atom IDs; grain is not an atom type.',
      interface_normal:'y',
      interface_normal_vector:[0,1,0],
      in_plane_axes:['x','z'],
      nominal_interface_positions_A:[...boundaryPositions],
      interface_convention:custom?'The one nominal interface is at the box midpoint; outer faces are free surfaces.':
        'The lower-y face and its periodic upper-y image are one interface; the other is the box midpoint.',
      ...(custom?{lammps_boundary_recommendation:['m','m','m']}:{}),
      caveat:custom?'Unrelaxed finite seed. Free surfaces and their edges contribute to total energy; a periodic two-boundary excess-energy formula does not apply.':
        'Minimize with the intended potential before analysis. The two interfaces need not be equivalent or minimum-energy.'
    }
  };
  return {name,data:lmp.join('\n')+'\n',metadata:md,extxyz:ext.join('\n')+'\n'};
}
function download(kind,model,element,options){
  const out=serialize(model,element,options);
  const suffix={data:'.data',metadata:'.json',extxyz:'.extxyz'};
  if(!Object.hasOwn(suffix,kind))throw Error('Unknown polyLab file type.');
  const payload=kind==='metadata'?JSON.stringify(out.metadata,null,2)+'\n':out[kind];
  const a=document.createElement('a');
  a.download=out.name+suffix[kind];
  a.href=URL.createObjectURL(new Blob([payload],{type:kind==='metadata'?'application/json':'text/plain'}));
  a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),1000);
}
async function continueToDesigner(model,element,options){
  if(new URLSearchParams(location.search).has('qs'))throw Error('Open polyLab from Custom Build, not a guided Quick Start project.');
  if(!root.DLStore)throw Error('Shared project storage is unavailable. Download the data and JSON and import them in Simulation Designer.');
  const out=serialize(model,element,options);
  await root.SFProjectChemistry?.checkData(new File([out.data],out.name+'.data'),out.metadata);
  if(root.SFEnergyHandoff?.active){
    await root.SFEnergyHandoff.receive({data:new File([out.data],out.name+'.data',{type:'text/plain'}),metadata:out.metadata,mcSiteManifest:options?.mcSiteManifest});
    location.href=root.SFEnergyHandoff.href('energy/index.html');return true;
  }
  const current=await root.DLStore.get();
  if(current&&!root.confirm('Replace the active Custom Build project with this polyLab bicrystal? The prior configuration, protocol, potential files and compiled inputs will be removed from this workspace. Downloaded files are unaffected.')){
    return false;
  }
  const latest=await root.DLStore.get();
  if(current?.id!==latest?.id)throw Error('The active Custom Build project changed. Review it before trying again.');
  const context=root.SFStage;context?.assert();context?.setNEB(null);context?.invalidate();const destination=new URL(context?.valid?context.href('simulation/index.html'):'../simulation/index.html',location.href);
  const key=context?.valid?context.draftKey():'SimsForge:'+new URL('../',location.href).pathname;
  const newId=root.crypto?.randomUUID?.()??('polylab-'+Date.now()+'-'+Math.random().toString(36).slice(2));
  await root.DLStore.put({schema_version:1,id:newId,
    data:new File([out.data],out.name+'.data',{type:'text/plain'}),metadata:out.metadata,
    ...(options?.mcSiteManifest?{mcSiteManifest:options.mcSiteManifest,mcSiteManifestName:'polylab-interstitial-sites.json'}:{}),
    configuration_origin:'polyLab '+out.metadata.parent+(out.metadata.pbc.every(x=>!x)?' custom grain boundary':' bicrystal'),compiled:null,geometryChanged:true});
  localStorage.setItem(key+':lab',JSON.stringify('polylab'));
  localStorage.setItem(key+':pendingGeometry','false');
  localStorage.setItem(key+':stale','true');
  location.href=destination.href;
  return true;
}
const api=Object.freeze({elements,forParent,applyChemistry,serialize,download,continueToDesigner});
root.PolyLabExport=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
