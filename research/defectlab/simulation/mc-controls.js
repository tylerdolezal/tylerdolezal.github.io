/* Validation and labels for the discrete Python Monte Carlo stage controls. */
(function (root){
'use strict';
const names=Object.freeze({hybrid_c_sgc:"Canonical + semi-grand (MC)",hybrid_c_sgc_gcmc:"Canonical + semi-grand + fixed-site GC (MC)",canonical_swap:'Canonical identity swaps (MC)',sgc_transmute:'Semi-grand transmutation (SGC MC)',fixed_site_gcmc:'Fixed-site insertion / deletion (GCMC)',hybrid_c_gcmc:'Canonical + fixed-site GC (MC)',hybrid_sgc_gcmc:'Semi-grand + fixed-site GC (MC)'});
const limits=Object.freeze({maxAttempts:2000000,maxSeed:2147483647,maxCatalogBytes:20*1024*1024});
const defaults=Object.freeze({
 hybrid_c_sgc:{attempts:10000,temperature_K:900,seed:492845,swap_types:[1,2],active_types:[1,2],reference_type:1,delta_mu_eV:{1:0},swap_move_fraction:.5},
 hybrid_c_sgc_gcmc:{attempts:10000,temperature_K:900,seed:492845,swap_types:[1,2],active_types:[1,2],reference_type:1,delta_mu_eV:{1:0},swap_move_fraction:.5,gc_move_fraction:.33,interstitial_type:null,mu_eV:null},
  canonical_swap:Object.freeze({attempts:10000,temperature_K:900,seed:492845,swap_types:Object.freeze([1,2])}),
  sgc_transmute:Object.freeze({attempts:10000,temperature_K:900,seed:492845,
    active_types:Object.freeze([1,2]),reference_type:1,delta_mu_eV:Object.freeze({1:0})}),
  fixed_site_gcmc:Object.freeze({attempts:10000,temperature_K:900,seed:492845,interstitial_type:2,mu_eV:null}),
  hybrid_c_gcmc:Object.freeze({attempts:10000,temperature_K:900,seed:492845,swap_types:Object.freeze([1,2]),interstitial_type:null,mu_eV:null,gc_move_fraction:.5}),
  hybrid_sgc_gcmc:Object.freeze({attempts:10000,temperature_K:900,seed:492845,active_types:Object.freeze([1,2]),reference_type:1,delta_mu_eV:Object.freeze({1:0}),interstitial_type:null,mu_eV:null,gc_move_fraction:.5})
});
const isMC=kind=>Object.hasOwn(names,kind);
const hasSGC=kind=>kind==='sgc_transmute'||kind==='hybrid_sgc_gcmc'||kind==='hybrid_c_sgc'||kind==='hybrid_c_sgc_gcmc';
const hasC=kind=>kind==='canonical_swap'||kind==='hybrid_c_gcmc'||kind==='hybrid_c_sgc'||kind==='hybrid_c_sgc_gcmc';
const hasGC=kind=>kind==='fixed_site_gcmc'||kind==='hybrid_sgc_gcmc'||kind==='hybrid_c_gcmc'||kind==='hybrid_c_sgc_gcmc';
function kindForMoves(substitutional,gc){
 if(substitutional==='both')return gc?'hybrid_c_sgc_gcmc':'hybrid_c_sgc';
 if(substitutional==='canonical')return gc?'hybrid_c_gcmc':'canonical_swap';
 if(substitutional==='semi-grand')return gc?'hybrid_sgc_gcmc':'sgc_transmute';
 return substitutional==='off'&&gc?'fixed_site_gcmc':null;
}
function movesOf(kind){return {substitutional:hasSGC(kind)&&hasC(kind)?'both':hasSGC(kind)?'semi-grand':hasC(kind)?'canonical':'off',gc:hasGC(kind)};}
function populatedSGC(structure,reserved=[]){
 const active_types=structure?Array.from({length:structure.t},(_,i)=>i+1).filter(id=>structure.counts[id]>0&&!reserved.includes(id)):[];
 const reference_type=active_types[0]??null;
 return {active_types,reference_type,delta_mu_eV:reference_type===null?{}:{[reference_type]:0}};
}
function permissions(s,structure,metadata,reserved=[]){
 const ids=Array.from({length:structure?.t??0},(_,i)=>i+1);
 const info=metadata?.interstitials,valid=info?.schema==='simsforge.crystal-interstitials.v1'&&metadata.count===structure?.n;
 const initial={host:ids.filter(t=>!reserved.includes(t)&&structure.counts[t]>0),oct:[],tet:[]};
 if(valid){for(const f of ['oct','tet'])initial[f]=Object.values(info.sublattices[f]?.species_type_ids??{});}
 if(hasC(s.kind)&&!hasSGC(s.kind)&&!valid)initial.host=(s.swap_types??[]).filter(t=>initial.host.includes(t));
 if(hasSGC(s.kind))initial.host=(s.active_types??initial.host).filter(t=>!reserved.includes(t));
 // A geometric GC catalog is not a crystallographic octahedral sublattice.
 // Its permission follows the reserved insertion type, never stale C permissions.
 if(hasGC(s.kind)){
  const type=s.interstitial_type;
  return {host:hasC(s.kind)||hasSGC(s.kind)?initial.host:[],oct:[],tet:[],
   catalog:ids.includes(type)&&!structure.counts[type]?[type]:[]};
 }
 return s.site_permissions??initial;
}
function siteEnabled(s,metadata){return s.kind==='canonical_swap'&&!!s.site_permissions;}
// Equivalent attempted sweeps are a normalization, not a claim that all
// sites were visited or that samples are independent. Use the parsed cell,
// never an editable count or an inferred chemical composition.
function sweepEstimate(s,structure,{prior=[],reserved=[],catalog=null,metadata=null}={}){
 if(!s||!isMC(s.kind)||s.sgcStudy?.mode==='calibrate'||!Number.isSafeInteger(s.attempts)||s.attempts<1||s.attempts>limits.maxAttempts)return null;
 const counts=structure?.counts,n=structure?.n;
 if(!counts||!Number.isSafeInteger(n)||n<1||Object.values(counts).some(v=>!Number.isSafeInteger(v)||v<0)||Object.values(counts).reduce((a,b)=>a+b,0)!==n)return null;
 const gc=hasGC(s.kind),sub=hasSGC(s.kind)||hasC(s.kind);
 const types=hasSGC(s.kind)?s.active_types:s.site_permissions?.host??s.swap_types;
 const active=sub&&Array.isArray(types)&&new Set(types).size===types.length&&types.every(t=>Number.isSafeInteger(t)&&t>=1&&t<=structure.t&&!reserved.includes(t))?types.reduce((a,t)=>a+(counts[t]??0),0):0;
 let initial=prior.some(p=>hasGC(p.kind)||p.site_permissions?.oct?.length||p.site_permissions?.tet?.length||hasSGC(p.kind)&&(!Array.isArray(p.active_types)||p.active_types.some(t=>types?.includes(t))&&p.active_types.some(t=>!types?.includes(t))));
 let denominator=active,label='';
 if(gc){
  // The catalog defines attempted site sweeps, even when the GC species is empty.
  const sites=catalog&&!catalogErrors(catalog,structure,metadata).length?catalog.sites.length:0;
  if(sites&&(!sub||active)){denominator=sites+active;label=sub?'substitutional + catalog sites':'catalog sites';}
  else {denominator=n;label='initial atom population';initial=true;}
 }else if(s.site_permissions?.oct?.length||s.site_permissions?.tet?.length){
  // Occupied interstitial relocation is not an insertion/deletion site sweep.
  denominator=n;label='initial atom population';initial=true;
 }else if(!active||!Array.isArray(types)||types.length<2||!hasSGC(s.kind)&&types.filter(t=>counts[t]>0).length<2){
  denominator=n;label='initial atom population';initial=true;
 }
 if(initial&&!label)label='initial participating atom population';
 return denominator>0?{value:s.attempts/denominator,label}:null;
}
function equivalentSweeps(s,structure,options){return sweepEstimate(s,structure,options)?.value??null;}
function siteErrors(s,structure,metadata,index){
 if(!siteEnabled(s,metadata))return [];
 const p=s.site_permissions,info=metadata?.interstitials,decorated=info?.schema==='simsforge.crystal-interstitials.v1'&&metadata.count===structure?.n;
 const invalid=['host','oct','tet'].some(f=>!Array.isArray(p[f])||new Set(p[f]).size!==p[f].length||p[f].some(t=>!Number.isInteger(t)||t<1||t>structure?.t));
 if(invalid)return ['Invalid lattice permissions.'];
 const inter=p.oct.length+p.tet.length>0,host=p.host.filter(t=>structure?.counts[t]>0).length>=2;
 const mobile=decorated&&['oct','tet'].some(f=>Object.values(info.sublattices[f]?.species_type_ids??{}).some(t=>p[f].includes(t)));
 const errors=[];
 if(inter&&!decorated)errors.push('Interstitial relocation requires original crystalLab site metadata.');
 if(decorated&&!info.grid)errors.push('Regenerate this crystal in crystalLab to obtain the new site catalog.');
 if(decorated&&index!==0)errors.push('Site canonical MC must start on the original ideal crystal; place relaxation afterwards.');
 if(!host&&!mobile)errors.push('Enable at least two populated host species or an occupied interstitial species.');
 if(host&&mobile&&!(s.interstitial_move_fraction>0&&s.interstitial_move_fraction<1))errors.push('Set interstitial move share strictly between 0 and 100%.');
 return errors;
}
const inRange=(a,min,max)=>Number.isSafeInteger(a)&&a>=min&&a<=max;
function catalogErrors(catalog,structure,metadata){
  const surface=catalog?.schema==='simsforge.adsorption-sites.v1';
  const policy=root.SimsForgeGBScope??(typeof module==='object'&&module.exports?require('../src/gb-scope.js'):null);
  if(!catalog)return [policy?.catalogError(null,metadata)||'Choose a polyLab interstitial or slabLab adsorption site catalog JSON.'];
  if(typeof catalog!=='object'||(surface?catalog.frame!=='slab-normal-z':catalog.schema!=='simsforge.interstitial-sites.v1'||catalog.frame!=='gb-normal-y-depth-z')){
    return ['Use an original polyLab or slabLab fixed-site catalog.'];
  }
  if(!Array.isArray(catalog.pbc)||catalog.pbc.length!==3||!(surface?catalog.pbc[0]===true&&catalog.pbc[1]===true&&catalog.pbc[2]===false:catalog.pbc.every(x=>x===true)))return ['The catalog must have periodic bulk or in-plane periodic slab boundaries.'];
  if(!inRange(catalog.host_atom_count,1,Number.MAX_SAFE_INTEGER)||!inRange(catalog.host_id_max,catalog.host_atom_count,Number.MAX_SAFE_INTEGER)||catalog.host_id_max!==catalog.host_atom_count)return ['The site catalog is missing valid host count or contiguous ID information.'];
  if(!Array.isArray(catalog.sites)||!catalog.sites.length||catalog.sites.length>24000)return ['The site catalog needs 1–24,000 unoccupied interstitial sites.'];
  const b=catalog.bounds;
  if(!Array.isArray(b?.lo)||!Array.isArray(b?.hi)||b.lo.length!==3||b.hi.length!==3||
     b.lo.some((n,i)=>!Number.isFinite(n)||!Number.isFinite(b.hi[i])||b.hi[i]<=n)){
    return ['The site catalog is missing valid host bounds.'];
  }
  if(surface&&!Array.isArray(catalog.host_reference))return ['Regenerate the slabLab catalog with original host coordinates.'];
  const ids=new Set();
  for(const site of catalog.sites){
    if(typeof site?.id!=='string'||!/^[a-zA-Z0-9_.-]{1,72}$/.test(site.id)||ids.has(site.id)||site.occupancy!==null||(surface&&(!['upper','lower'].includes(site.side)||typeof site.kind!=='string'||!site.kind))||
      !Array.isArray(site.position_A)||site.position_A.length!==3||site.position_A.some((n,i)=>!Number.isFinite(n)||n<b.lo[i]||n>=b.hi[i])){
      return ['Every catalog site needs a unique ID and an in-box position, and must start unoccupied.'];
    }
    ids.add(site.id);
  }
  const scoped=policy?.catalogError(catalog,metadata);if(scoped)return [scoped];
  if(!structure)return [];
  if(catalog.host_atom_count!==structure.n||catalog.host_id_max!==structure.maxId)return ['The catalog host atom count or maximum atom ID does not match the imported geometry.'];
  if(['x','y','z'].some((x,i)=>Math.abs(b.lo[i]-structure.b[x][0])>1e-7||Math.abs(b.hi[i]-structure.b[x][1])>1e-7))return ['The catalog box does not match the imported geometry.'];
  return [];
}
// A new geometry owns its catalog. An explicitly cleared draft is not a
// request to revive a previous catalog. Older records may store only one field.
// UI description only: the actual catalog and compiler validation remain authoritative.
function catalogPermissionInfo(catalog,structure,metadata){
 const valid=!!structure&&!!catalog&&!catalogErrors(catalog,structure,metadata).length;
 const surface=catalog?.schema==='simsforge.adsorption-sites.v1';
 return {valid,count:valid?catalog.sites.length:0,
  label:surface?'Adsorption catalog':'Interstitial catalog',
  scope:valid&&catalog.search?.ignore_pbc_gb===true?'Central grain boundary only':null};
}
function restoredCatalog(project,structure,metadata){
 const draft=project?.draftDesign;
 const source=project?.geometryChanged&&Object.hasOwn(project,'mcSiteManifest')?project:
  draft&&Object.hasOwn(draft,'mcSiteManifest')?draft:project;
 const manifest=source?.mcSiteManifest??null;
 if(!manifest)return {manifest:null,name:'',error:''};
 const errors=catalogErrors(manifest,structure,metadata);
 return errors.length?{manifest:null,name:'',error:errors.join(' ')}:
  {manifest,name:source.mcSiteManifestName||project?.mcSiteManifestName||'',error:''};
}
// A regenerated structure can legitimately give an old element a new ID.
 // Never reinterpret numeric SGC reference/field or GC reservoir IDs in that case.
function speciesRebinding(before,after){
 const entries=t=>Object.entries(t??{}).map(([id,v])=>[+id,typeof v==='string'?v:v?.element??'']);
 const old=entries(before),next=entries(after);
 if(!old.length||!next.length)return null;
 if(old.length===next.length&&old.every(([id,e])=>next.some(([j,x])=>id===j&&e===x)))return null;
 const map=id=>{
  const e=old.find(([j])=>j===id)?.[1];
  if(!/^[A-Z][a-z]?$/.test(e??'')||old.filter(([,x])=>x===e).length!==1)return null;
  const found=next.filter(([,x])=>x===e);
  return found.length===1?found[0][0]:null;
 };
 const list=ids=>Array.isArray(ids)&&ids.every(id=>map(id)!==null)?ids.map(map):null;
 function stage(s){
  if(!isMC(s.kind))return s;
  const x={...s};
  if(hasC(s.kind))x.swap_types=list(s.swap_types)??[];
  if(s.site_permissions)x.site_permissions=Object.fromEntries(['host','oct','tet'].map(f=>[f,list(s.site_permissions[f])??[]]));
  if(hasSGC(s.kind)){
   const active=list(s.active_types),ref=map(s.reference_type);
   const fields=Object.entries(s.delta_mu_eV??{}),valid=!!active&&ref!==null&&active.includes(ref)&&fields.every(([k])=>map(+k)!==null);
   x.active_types=valid?active:[];x.reference_type=valid?ref:null;
   x.delta_mu_eV=valid?Object.fromEntries(fields.map(([k,v])=>[map(+k),v])):{};
   if(s.sgcStudy)x.sgcStudy={...s.sgcStudy,...(!valid?{values:'',initialMu:'',confirmBulk:false}:{}),...(old.length!==next.length||old.some(([,e])=>!next.some(([,v])=>e===v))?{confirmBulk:false}:{})};
  }
  if(hasGC(s.kind)){x.interstitial_type=map(s.interstitial_type);if(x.interstitial_type===null)x.mu_eV=null;}
  return x;
 }
 function study(s){if(!s||s.intent!=='csro')return s;const pair=list(s.pair);return pair?{...s,pair}:{...s,intent:'diagnostics',pair:[]};}
 return {stage,study};
}
function rebaseSGC(stage,types,reference){
  const active=Array.from(new Set(types.filter(n=>Number.isSafeInteger(n)&&n>0))).sort((a,b)=>a-b);
  const next=active.includes(reference)?reference:active[0]??null;
  const old=stage.delta_mu_eV??{};
  const baseline=Number.isFinite(old[next])?old[next]:null;
  const delta={};
  for(const id of active){
    if(id===next){delta[id]=0;continue;}
    if(baseline!==null&&Number.isFinite(old[id])){
      const offset=old[id]-baseline;
      if(Number.isFinite(offset))delta[id]=Object.is(offset,-0)?0:offset;
    }
  }
  return {active_types:active,reference_type:next,delta_mu_eV:delta};
}
const gcMinDefaults=Object.freeze({algorithm:'cg',etol:0,ftol_eV_A:1e-6,max_iterations:10000,max_evaluations:100000});
function gcSettings(s,metadata,mapping,context={}){
 const check=(ok,message)=>{if(!ok)throw Error(message)};
 const mode=s.gc_sampling??'static', reservoir=s.gc_reservoir??{mode:'manual'};
 check(['static','relaxation-assisted'].includes(mode),'Unknown GC sampling mode.');
 check(['manual','bulk_concentration'].includes(reservoir.mode),'Unknown GC reservoir mode.');
 const out={gc_sampling:mode};
 if(mode==='relaxation-assisted'){
  check(!s.pairRole&&!context.paired,'MC/MD requires static GC moves.');
  check(!metadata?.frozen_atom_ids?.length&&!metadata?.mechanical?.enabled,'Relaxation-assisted GC requires no frozen atoms or mechanical grips.');
  check(context.totalStages==null||context.totalStages===1,'Relaxation-assisted GC currently requires a standalone MC stage.');
 }
 check(s.pairRole!=='mc'||s.cycles===1,'Fixed-site GC/MD supports one MC → MD handoff only; repeated GC requires a new mobile-site proposal method.');
 if(mode==='relaxation-assisted'||reservoir.mode==='bulk_concentration'){
  const m={...gcMinDefaults,...s.gc_minimization};
  check(Object.keys(m).length===5&&m.algorithm==='cg'&&Number.isFinite(m.etol)&&m.etol>=0&&m.etol<=1&&Number.isFinite(m.ftol_eV_A)&&m.ftol_eV_A>0&&m.ftol_eV_A<=1&&['max_iterations','max_evaluations'].every(k=>Number.isSafeInteger(m[k])&&m[k]>=1&&m[k]<=10000000),'Invalid shared GC CG convergence settings.');
  out.gc_minimization=m;
 }
 if(reservoir.mode==='manual'){
  check(Number.isFinite(s.mu_eV),'Enter a finite effective chemical potential in eV.');
  out.mu_eV=s.mu_eV;return out;
 }
 const lattice=metadata?.parent,a=metadata?.lattice_parameter,element=metadata?.parent_element;
 const ratio=metadata?.c_over_a??metadata?.ratio;
 check(['FCC','BCC','HCP'].includes(lattice)&&Number.isFinite(a)&&a>=.5&&a<=20&&typeof element==='string'&&(lattice!=='HCP'||Number.isFinite(ratio)&&ratio>=1&&ratio<=3),'Bulk reference requires native parent element, lattice and lattice parameter metadata (including HCP c/a). Otherwise use manual μ.');
 const matches=mapping.flatMap((e,i)=>e===element?[i+1]:[]);
 const species=mapping[s.interstitial_type-1];
 check(matches.length===1&&/^[A-Z][a-z]?$/.test(species??'')&&species!==element,'Bulk reference requires unique, distinct parent and insertion element mappings.');
 check(['ppm','at%'].includes(reservoir.unit)&&['oct','tet'].includes(reservoir.site_family)&&Number.isFinite(reservoir.concentration),'Enter a bulk atomic concentration and reference interstitial site family.');
 const x=reservoir.concentration/(reservoir.unit==='ppm'?1e6:100),m=(lattice==='BCC'?3:1)*(reservoir.site_family==='tet'?2:1);
 check(x>0&&x<1&&x/(m*(1-x))<1,'Bulk atomic concentration must be positive and below the selected sublattice capacity.');
 const values=(raw,fallback)=>{if(raw==null||raw.trim()==='')return [fallback];const tokens=raw.trim().split(/[\s,]+/);const a=tokens.map(Number);check(a.length<=100&&a.every(Number.isFinite)&&new Set(a).size===a.length,'Enter unique finite sweep values (up to 100 conditions).');return a;};
 const temps=values(reservoir.sweep_temperatures,s.temperature_K),concs=values(reservoir.sweep_concentrations,reservoir.concentration);
 check(temps.every(t=>t>=.01&&t<=1e6)&&concs.every(c=>{const z=c/(reservoir.unit==='ppm'?1e6:100);return z>0&&z<1&&z/(m*(1-z))<1;}),'Invalid GC temperature or concentration sweep.');
 if(reservoir.sweep_temperatures?.trim()||reservoir.sweep_concentrations?.trim()){
   check((context.totalStages==null||context.totalStages===1)&&!s.pairRole&&!context.paired,'GC concentration sweeps require a standalone MC stage.');
   check(temps.length*concs.length<=100,'Limit GC studies to 100 conditions.');
   out.gc_conditions=temps.flatMap(temperature_K=>concs.map(concentration=>({temperature_K,concentration,unit:reservoir.unit})));
 }


 out.bulk_reference={parent_element:element,parent_type:matches[0],interstitial_element:species,lattice,a_A:a,
   ...(lattice==='HCP'?{c_over_a:ratio}:{}),site_family:reservoir.site_family,concentration:reservoir.concentration,unit:reservoir.unit};
 return out;
}
function stageErrors(s,{structure,boundary,catalog,index,totalGCMC,totalStages,guided,metadata,mapping=[],priorInterstitialTypes=[]}){
  const messages=[];
  if(guided)messages.push('Monte Carlo stages are only available in Custom Build.');
  if(!inRange(s.attempts,1,limits.maxAttempts))messages.push('attempts must be an integer from 1 to 2,000,000.');
  if(!Number.isFinite(s.temperature_K)||s.temperature_K<0.01||s.temperature_K>1e6)messages.push('temperature must be 0.01–1,000,000 K.');
  if(!inRange(s.seed,1,limits.maxSeed))messages.push('seed must be an integer from 1 to 2,147,483,647.');
  const slab=hasGC(s.kind)&&catalog?.schema==='simsforge.adsorption-sites.v1'&&boundary?.join(' ')==='p p f';
  if(structure&&(!Array.isArray(boundary)||boundary.length!==3||!boundary.every(x=>x==='p')&&!slab))messages.push('use a periodic orthogonal atomic cell, or a p p f slab with its adsorption catalog.');
  if(slab&&totalStages>1)messages.push('surface fixed-site GC must be a standalone stage.');
  if(metadata?.mechanical?.enabled||metadata?.frozen_atom_ids?.length&&!(slab&&s.kind==='fixed_site_gcmc'))messages.push('Python MC stages do not support preassigned fixed atom groups or mechanical grips.');
  const validType=n=>structure?inRange(n,1,structure.t):inRange(n,1,Number.MAX_SAFE_INTEGER);
  messages.push(...siteErrors(s,structure,metadata,index));
  if(metadata?.interstitials?.schema==='simsforge.crystal-interstitials.v1'&&(hasGC(s.kind)||hasC(s.kind)&&hasSGC(s.kind)))messages.push('Combined or GC moves on an initially occupied crystal catalog are not yet validated; use standalone canonical MC or an original empty-site GC catalog.');
  if(hasC(s.kind)&&!siteEnabled(s,metadata)&&(!Array.isArray(s.swap_types)||s.swap_types.length!==2||!s.swap_types.every(validType)||s.swap_types[0]===s.swap_types[1])){
    messages.push('choose two distinct atom type IDs declared in the data file.');
  }
  if(hasC(s.kind)&&!siteEnabled(s,metadata)&&structure&&s.swap_types?.length===2&&!s.swap_types.every(id=>structure.counts[id]>0)){
    messages.push('both selected atom types must be populated in the imported host.');
  }
  if(hasC(s.kind)&&!siteEnabled(s,metadata)&&s.swap_types?.some(id=>priorInterstitialTypes.includes(id))){
    messages.push('keep reserved fixed-site interstitial species out of canonical swaps.');
  }
  if(hasC(s.kind)&&hasGC(s.kind)&&s.swap_types?.some(id=>id===s.interstitial_type||mapping[s.interstitial_type-1]&&mapping[id-1]===mapping[s.interstitial_type-1]))messages.push('Exclude the GC element from swaps.');
  if(hasSGC(s.kind)){
    const types=s.active_types;
    if(!Array.isArray(types)||types.length<2||new Set(types).size!==types.length||!types.every(validType)){
      messages.push('select at least two distinct atom types declared in the data file.');
    }else{
      if(structure&&!types.some(id=>structure.counts[id]>0))messages.push('at least one active type must be populated in the imported host.');
      if(types.some(id=>priorInterstitialTypes.includes(id)||hasGC(s.kind)&&(id===s.interstitial_type||mapping[s.interstitial_type-1]&&mapping[id-1]===mapping[s.interstitial_type-1])))messages.push('keep the fixed-site interstitial species out of the substitutional pool.');
      const labels=types.map(id=>mapping[id-1]).filter(Boolean);
      if(new Set(labels).size!==labels.length)messages.push('map each active type to a distinct chemical element.');
      if(!types.includes(s.reference_type))messages.push('choose one active type as the chemical potential reference.');
      else{
        const delta=s.delta_mu_eV;
        if(delta&&typeof delta==='object'&&!Array.isArray(delta)&&delta[s.reference_type]!==0){
          messages.push('the reference difference is exactly 0 eV; reselect the reference species.');
        }
        if(!delta||typeof delta!=='object'||Array.isArray(delta)||
           Object.keys(delta).length!==types.length||types.some(id=>!Object.hasOwn(delta,id)||!Number.isFinite(delta[id]))){
          messages.push('enter explicit finite chemical potential differences for every nonreference species.');
        }
      }
    }
  }
  if(hasC(s.kind)&&hasSGC(s.kind)){if(!s.swap_types?.every(t=>s.active_types?.includes(t)))messages.push("Swap species must belong to the SGC pool.");if(!(s.swap_move_fraction>0&&s.swap_move_fraction<1))messages.push("Invalid swap fraction.");}
  if(hasGC(s.kind)){
    if(index!==0||totalGCMC!==1)messages.push('add exactly one fixed-site GCMC stage and put it first. Start from an empty-site host and matching catalog.');
    if(!validType(s.interstitial_type)||structure&&structure.counts[s.interstitial_type]>0)messages.push('choose a declared but initially unoccupied interstitial type.');
    if(s.exclusion_A!=null&&(!Number.isFinite(s.exclusion_A)||s.exclusion_A<0||s.exclusion_A>1e6))messages.push('minimum occupied-site separation must be 0–1,000,000 Å.');
    try{gcSettings(s,metadata,mapping,{totalStages});}catch(e){messages.push(e.message);}
    if((hasGC(s.kind)&&s.kind!=='fixed_site_gcmc')&&!(Number.isFinite(s.gc_move_fraction)&&s.gc_move_fraction>0&&s.gc_move_fraction<1))messages.push('set the fixed-site GC proposal fraction strictly between 0 and 1.');
    messages.push(...catalogErrors(catalog,structure,metadata));
    if(catalog&&(hasGC(s.kind)&&s.kind!=='fixed_site_gcmc')&&!Array.isArray(catalog.host_reference))messages.push('Combined SGC and fixed-site GC requires a site catalog with reference coordinates for this exact host.');
  }
  return messages;
}
const api=Object.freeze({names,limits,defaults,isMC,hasC,hasSGC,hasGC,kindForMoves,movesOf,populatedSGC,catalogErrors,catalogPermissionInfo,restoredCatalog,stageErrors,rebaseSGC,permissions,siteEnabled,siteErrors,equivalentSweeps,sweepEstimate,speciesRebinding,gcSettings,gcMinDefaults});
root.SimsForgeMCControls=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
