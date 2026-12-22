/* Shared structure and native LAMMPS compiler for independent energy comparisons. */
(function(root){
'use strict';
const axes=['x','y','z'], element=/^[A-Z][a-z]?$/;
function parse(text,metadata={}){
 const b={},types={},atoms=[],ids=new Set();let n,t,section='';
 for(const raw of text.split(/\r?\n/).slice(1)){
  const [body,comment='']=raw.split('#',2),line=body.trim();if(!line)continue;
  const a=line.split(/\s+/);let m;
  if((m=line.match(/^(\d+) atoms$/))){n=+m[1];continue}
  if((m=line.match(/^(\d+) atom types$/))){t=+m[1];continue}
  if(a.length===4&&axes.some(k=>a[2]===k+'lo'&&a[3]===k+'hi')){b[a[2][0]]=a.slice(0,2).map(Number);continue}
  if(/\bxy xz yz$|\bavec$|\bbvec$|\bcvec$/.test(line))throw Error('Only orthogonal atomic cells are supported.');
  if(/^[A-Za-z]/.test(line)){section=line;if(section==='Atoms'&&comment.trim()&&comment.trim()!=='atomic')throw Error('Only atom_style atomic is supported.');continue}
  if(section==='Masses'){const id=+a[0],mass=+a[1],e=comment.trim()||metadata?.typeMap?.[id]||'';if(a.length!==2||!Number.isSafeInteger(id)||id<1||types[id]||!(mass>0&&Number.isFinite(mass))||!element.test(e))throw Error('Each Masses row must have a valid element label (e.g. 1 55.845 # Fe).');types[id]={mass,element:e}}
  if(section==='Atoms'){const [id,type,...v]=a.map(Number);if(![5,8].includes(a.length)||!Number.isSafeInteger(id)||id<1||ids.has(id)||!Number.isSafeInteger(type)||type<1||v.some(x=>!Number.isFinite(x))||(v.length===6&&v.slice(3).some(x=>!Number.isSafeInteger(x))))throw Error('Invalid atomic coordinate row.');ids.add(id);atoms.push({id,type,p:v.slice(0,3),image:v.length===6?v.slice(3):[0,0,0]})}
 }
 if(!n||!t||n!==atoms.length||n>1000000||Object.keys(types).length!==t||Array.from({length:t},(_,i)=>i+1).some(i=>!types[i])||atoms.some(a=>!types[a.type])||axes.some(k=>!b[k]||!b[k].every(Number.isFinite)||b[k][1]<=b[k][0]))throw Error('Incomplete or inconsistent atomic data file.');
 return {b,types,atoms};
}
function composition(s){const counts={};for(const a of s.atoms){const e=s.types[a.type].element;counts[e]=(counts[e]||0)+1}return counts}
function duplicate(s){return structuredClone(s)}
function distance2(s,p,q,boundary){return p.reduce((sum,x,i)=>{let d=x-q[i],L=s.b[axes[i]][1]-s.b[axes[i]][0];if(boundary[i]==='p')d-=Math.round(d/L)*L;return sum+d*d},0)}
function insert(s,e,mass,p,boundary){
 if(!element.test(e)||!Number.isFinite(mass)||mass<=0||p.length!==3||p.some((x,i)=>!Number.isFinite(x)||x<s.b[axes[i]][0]||x>=s.b[axes[i]][1]))throw Error('Enter a species, positive mass and coordinates inside the cell.');
 if(s.atoms.length>=1000000)throw Error('Atom limit reached.');
 if(s.atoms.some(a=>distance2(s,p,a.p,boundary)<.25))throw Error('Insertion is within 0.5 Å of an existing atom.');
 let t=+Object.keys(s.types).find(k=>s.types[k].element===e);
 if(!t){t=Object.keys(s.types).length+1;s.types[t]={element:e,mass}}else if(Math.abs(s.types[t].mass-mass)>0.01)throw Error('Mass differs from the existing species.');
 const id=s.atoms.reduce((v,a)=>Math.max(v,a.id),0)+1;if(!Number.isSafeInteger(id))throw Error('Atom ID limit exceeded.');
 s.atoms.push({id,type:t,p:[...p],image:[0,0,0]});
}
function idealSite(s,meta,family,boundary){
 if(meta?.geometry!=='bulk'||!boundary.every(v=>v==='p'))throw Error('Automatic sites require an ideal periodic bulk crystalLab configuration.');
 const a=Number(meta.lattice_parameter),parent=meta.parent,grid=meta.interstitials?.grid;
 let cell=grid?.cell_A,basis=grid?.basis?.[family],repeats=grid?.repeats;
 if(!cell||!basis||!repeats){if(meta.prototype)throw Error('Automatic sites require a saved parent-site catalog for ordered prototypes.');cell=parent==='HCP'?[a,Math.sqrt(3)*a,a*Number(meta.ratio)]:[a,a,a];basis=root.SFCrystalInterstitials?.templates?.[parent]?.[family];repeats=axes.map((k,i)=>Math.round((s.b[k][1]-s.b[k][0])/cell[i]));}
 if(!basis?.length||!cell?.every(x=>Number.isFinite(x)&&x>0)||!repeats?.every(x=>Number.isSafeInteger(x)&&x>0)||axes.some((k,i)=>Math.abs(repeats[i]*cell[i]-(s.b[k][1]-s.b[k][0]))>1e-5))throw Error('The saved parent lattice does not match the cell bounds.');
 const total=repeats.reduce((v,x)=>v*x,1)*basis.length;
 // Search center-out within the first 128 cells, not a materialized site catalog.
 const center=repeats.map(n=>Math.floor(n/2));let tried=0;
 for(let r=0;r<Math.max(...repeats)&&tried<128;r++)for(let z=-r;z<=r&&tried<128;z++)for(let y=-r;y<=r&&tried<128;y++)for(let x=-r;x<=r&&tried<128;x++){
  if(Math.max(Math.abs(x),Math.abs(y),Math.abs(z))!==r)continue;
  const ijk=[x,y,z].map((v,i)=>center[i]+v);if(ijk.some((v,i)=>v<0||v>=repeats[i]))continue;tried++;
  for(const frac of basis){const p=ijk.map((v,i)=>s.b[axes[i]][0]+(v+frac[i])*cell[i]);if(!s.atoms.some(a=>distance2(s,p,a.p,boundary)<.25))return p}
 }
 throw Error('No vacant ideal site found in the searched region ('+total+' catalog sites). Enter coordinates or upload a configuration.');
}
function compile(cases,file,potentialText,style,boundary,settings){
 if(cases.length<2||cases.length>80)throw Error('Provide 2–80 configurations.');
 if(!['pace','eam/alloy','eam/fs','adp'].includes(style))throw Error('Select a supported potential style.');
 if(!file?.size||!/^[\w.+-]+$/.test(file.name)||['.','..'].includes(file.name))throw Error('Upload one safely named potential file.');
 if(boundary.length!==3||boundary.some(x=>!['p','f','s','m'].includes(x)))throw Error('Select valid boundary conditions.');
 const {relax,ftol,maxiter,maxeval,ptol}=settings;
 if(!['fixed','iso'].includes(relax)||relax==='iso'&&!boundary.every(x=>x==='p')||!(Number.isFinite(ftol)&&ftol>0)||!Number.isSafeInteger(maxiter)||maxiter<1||!Number.isSafeInteger(maxeval)||maxeval<1||!(Number.isFinite(ptol)&&ptol>0))throw Error('Check minimization settings. Cell relaxation requires three periodic axes.');
 const masses={};
 for(const c of cases)for(const [k,m] of Object.entries(c.structure.types)){if(masses[m.element]!=null&&Math.abs(masses[m.element]-m.mass)>.01)throw Error('Inconsistent mass for '+m.element);masses[m.element]=m.mass}
 const mapping=Object.keys(masses).sort(),idmap=Object.fromEntries(mapping.map((e,i)=>[e,i+1]));
 let coeff;
 if(style==='pace')coeff=root.SFACE.commands(file.name,potentialText,mapping);
 else {const h=potentialText.split(/\r?\n/)[3]?.trim().split(/\s+/)||[];if(+h[0]!==h.length-1||mapping.some(e=>!h.slice(1).includes(e)))throw Error('Setfl header does not contain every species: '+mapping.join(', '));coeff='pair_style '+style+'\npair_coeff * * '+file.name+' '+mapping.join(' ')+'\n'}
 coeff=coeff.replace('pair_coeff * * '+file.name,'pair_coeff * * potentials/'+file.name);
 const types=Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e,mass:masses[e]}]));
 const files={'potential.mod':coeff,'postprocess.in':'# Energy comparison writes results independently for each configuration.\n'};
 const entries=cases.map((c,i)=>{
  const id='C'+String(i+1).padStart(3,'0'),s=c.structure,counts=composition(s),data='simsForge energy comparison '+id+'\n\n'+s.atoms.length+' atoms\n'+mapping.length+' atom types\n\n'+axes.map(k=>s.b[k].join(' ')+' '+k+'lo '+k+'hi').join('\n')+'\n\nMasses\n\n'+mapping.map(e=>idmap[e]+' '+masses[e]+' # '+e).join('\n')+'\n\nAtoms # atomic\n\n'+s.atoms.map(a=>[a.id,idmap[s.types[a.type].element],...a.p,...a.image].join(' ')).join('\n')+'\n';
  const rel='results/comparisons/'+id,init='units metal\ndimension 3\nboundary '+boundary.join(' ')+'\natom_style atomic\nread_data configuration/comparison/'+id+'.data\ninclude sims_file/potential.mod\nthermo 100\nthermo_style custom step pe atoms fnorm fmax press vol\nthermo_modify norm no\n';
  const input=init+'min_style cg\n'+(relax==='iso'?'fix sfrelax all box/relax iso 0.0 vmax 0.001\n':'')+'minimize 0 '+ftol+' '+maxiter+' '+maxeval+'\n'+(relax==='iso'?'unfix sfrelax\n':'')+'run 0\nprint "energy_eV,atoms,force_norm_eV_A,max_force_eV_A,pressure_bar,volume_A3" file '+rel+'/energy.csv screen no\nprint "$(pe:%.17g),$(atoms:%.0f),$(fnorm:%.17g),$(fmax:%.17g),$(press:%.17g),$(vol:%.17g)" append '+rel+'/energy.csv screen no\nwrite_data '+rel+'/final.data nocoeff\n';
  files['comparison_'+id+'.in']=input;
  if(i===0){files['main.in']=input;files['initialize.in']=init.replace('configuration/comparison/'+id+'.data','configuration/structure.data')}
  return {id,label:c.label.trim()||id,counts,atom_count:s.atoms.length,data:new File([data],id+'.data',{type:'text/plain'})}
 });
 const manifest={schema:'simsforge.energy-comparison.v1',reference:'C001',settings:{...settings},boundary:[...boundary],cases:entries.map(({data,...c})=>c)};
 const ref=entries[0],potential={manual:{pair_style:style,files:[file.name],atom_type_mapping:mapping,library_elements:[],meam_order_confirmed:false},commands:coeff};
 return {data:ref.data,potentialFiles:[file],design:{schema_version:1,structure:{filename:ref.data.name,atom_count:ref.atom_count,bounds_A:cases[0].structure.b,atom_types:types,counts:Object.fromEntries(mapping.map(e=>[idmap[e],ref.counts[e]||0])),boundary,atom_style:'atomic'},potential,protocol:[{id:1,kind:'energy_comparison',...settings}],logicalWorkflow:[{kind:'energy_comparison',count:entries.length}]},compiled:{schema_version:5,files},energyComparison:{manifest,cases:entries}};
}
const api={parse,composition,duplicate,insert,idealSite,compile};root.SFEnergy=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
