/* Preliminary header validation for LAMMPS ACE/YACE coefficients.
 * The complete numerical model is validated by LAMMPS run 0 in preflight. */
(function(root){
'use strict';
function elements(text){
 if(typeof text!=='string')return [];
 const matches=[...text.matchAll(/^elements\s*:\s*\[([^\]\r\n]+)\]\s*(?:#.*)?$/gm)];
 if(matches.length!==1||!/^embeddings\s*:/m.test(text)||!/^bonds\s*:/m.test(text)||!/^functions\s*:/m.test(text))return [];
 const list=matches[0][1].split(',').map(v=>v.trim().replace(/^['"]|['"]$/g,''));
 return list.length&&new Set(list).size===list.length&&list.every(v=>/^[A-Z][a-z]?$/.test(v))?list:[];
}
function commands(name,text,mapping){
 if(!/^[A-Za-z0-9_.+-]+\.yace$/i.test(name))throw Error('Use one safely named .yace ACE coefficient file.');
 const available=elements(text);
 if(!available.length)throw Error('Invalid YACE header: expected elements, embeddings, bonds and functions.');
 if(!Array.isArray(mapping)||!mapping.length||mapping.some(e=>!available.includes(e)))throw Error('ACE potential does not contain every mapped atom type. Available: '+available.join(', ')+'.');
 return 'pair_style pace\npair_coeff * * '+name+' '+mapping.join(' ')+'\n';
}
// Atom IDs are defined by the data file, never by a potential's element order.
const symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split(' ');
function structureLabels(types,n,metadata,declared={}){
 const ids=Object.keys(types).map(Number).sort((a,b)=>a-b);
 const metaTypes=metadata?.atom_types??metadata?.typeMap;
 if(metaTypes&&metadata.count!==undefined&&metadata.count!==n)throw Error('Atom-type metadata count disagrees with the structure.');
 if(metaTypes&&Object.keys(metaTypes).some(k=>!ids.includes(Number(k))))throw Error('Metadata declares an atom type absent from the structure.');
 return ids.map(id=>{
  const raw=types[id]?.element, m=metaTypes?.[id], meta=typeof m==='string'?m:m?.element;
  const d=declared[id], design=typeof d==='string'?d:d?.element;
  if(meta&&!symbols.includes(meta))throw Error('Invalid metadata element for atom type '+id+'.');
  if(raw&&meta&&raw!==meta)throw Error('Atom type '+id+' conflicts between Masses and structure metadata.');
  const source=meta||raw||'';
  if(source&&design&&source!==design)throw Error('Atom type '+id+' is '+source+' in the structure, not '+design+'.');
  return source||design||'';
 });
}
function dataLabels(text,metadata,declared){
 const n=Number(text.match(/^\s*(\d+)\s+atoms\s*$/m)?.[1]),t=Number(text.match(/^\s*(\d+)\s+atom types\s*$/m)?.[1]);
 const types={};let section='';
 for(const raw of text.split(/\r?\n/).slice(1)){
  const [value,comment='']=raw.split('#',2),line=value.trim();if(!line)continue;
  if(/^[A-Za-z]/.test(line)){section=line;continue;}
  if(section==='Masses'){const id=Number(line.split(/\s+/)[0]);if(!Number.isSafeInteger(id)||id<1||id>t||Object.hasOwn(types,id))throw Error('Invalid Masses type ID.');types[id]={element:symbols.includes(comment.trim())?comment.trim():''};}
 }
 if(!Number.isSafeInteger(t)||t<1||Object.keys(types).length!==t)throw Error('Map every declared atom type, including empty insertion types.');
 return structureLabels(types,n,metadata,declared);
}
function validateMapping(labels,mapping){
 if(!Array.isArray(mapping)||mapping.length!==labels.length||labels.some((e,i)=>!symbols.includes(e)||e!==mapping[i]))throw Error('Potential mapping must match every structure atom-type label in numeric order, including empty species.');
}
function setflElements(text){const h=text.split(/\r?\n/)[3]?.trim().split(/\s+/)||[];return +h[0]===h.length-1&&h.length>1&&h.slice(1).every(e=>symbols.includes(e))?h.slice(1):[];}
function eamCommands(style,files,mapping){
 if(style==='eam'){
  if(files.length!==mapping.length)throw Error('Upload one funcfl file per atom type, in type order.');
  for(const [i,f] of files.entries()){
   const header=f.text.split(/\r?\n/)[1]?.trim().split(/\s+/)??[];
   const z=Number(header[0]);if(!Number.isInteger(z)||z<1||z>symbols.length||header.length<4||symbols[z-1]!==mapping[i])throw Error('Funcfl atomic number for type '+(i+1)+' must identify '+mapping[i]+': '+f.name);
  }
  return 'pair_style eam\n'+files.map((f,i)=>'pair_coeff '+(i+1)+' '+(i+1)+' '+f.name).join('\n')+'\n';
 }
 if(files.length!==1||mapping.some(e=>!setflElements(files[0].text).includes(e)))throw Error('Invalid setfl header or missing mapped element.');
 return 'pair_style '+style+'\npair_coeff * * '+files[0].name+' '+mapping.join(' ')+'\n';
}
async function verifyProjectMapping(p,dataText){
 const m=p.design.potential.manual,labels=dataLabels(dataText??await p.data.text(),p.metadata,p.design.structure.atom_types);
 validateMapping(labels,m.atom_type_mapping);
 if(!['pace','eam','eam/alloy','eam/fs','adp'].includes(m.pair_style))return null;
 const files=await Promise.all(m.files.map(async name=>{const f=p.potentialFiles.find(f=>f.name===name);if(!f)throw Error('Missing potential file '+name);return {name,text:await f.text()};}));
 if(m.pair_style==='pace'&&files.length!==1)throw Error('ACE requires one YACE file.');
 const expected=m.pair_style==='pace'?commands(files[0].name,files[0].text,m.atom_type_mapping):eamCommands(m.pair_style,files,m.atom_type_mapping);
 if(p.design.potential.commands?.trim()!==expected.trim())throw Error('Potential commands do not match the validated files and structure atom-type mapping.');
 return expected.trim().split('\n').map((line,i)=>i?line.split(/\s+/).map(t=>m.files.includes(t)?'potentials/'+t:t).join(' '):line).join('\n');
}
const api=Object.freeze({elements,commands,structureLabels,dataLabels,validateMapping,setflElements,eamCommands,verifyProjectMapping});root.SFACE=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
