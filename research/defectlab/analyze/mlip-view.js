/* Static calculator outputs: no absolute-energy comparisons between models. */
(function(root){
'use strict';
const finite=x=>typeof x==='number'&&Number.isFinite(x);
async function discover(files){
 const docs=[];
 for(const file of files.filter(f=>f.name==='summary.json'&&f.size<=2*1024*1024)){
  let d;try{d=JSON.parse(await file.text())}catch{continue}
  if(d.schema!=='simsforge.ase-result.v1')continue;
  if(!['ase','lammps'].includes(d.backend?.engine)||!['emt','mace','chgnet'].includes(d.backend?.potential)||
     !['complete','not_converged'].includes(d.status)||!Number.isSafeInteger(d.atom_count)||d.atom_count<1||
     ![d.initial_energy_eV,d.final_energy_eV,d.energy_per_atom_eV,d.max_force_eV_A,d.volume_A3].every(finite)||
     d.max_force_eV_A<0||d.volume_A3<=0)throw Error('Invalid static calculator summary.');
  docs.push({path:file.webkitRelativePath||file.resultsRelativePath||file.name,data:d});
 }
 return docs;
}
function clear(){const e=document.getElementById('staticOutput');if(e)e.hidden=true}
function display(docs){
 const top=document.getElementById('staticOutput'),content=document.getElementById('staticContent');
 content.replaceChildren();
 const node=(tag,txt,parent)=>{const e=document.createElement(tag);e.textContent=txt;parent.append(e);return e};
 const fmt=x=>finite(x)?new Intl.NumberFormat(undefined,{maximumSignificantDigits:8}).format(x):'Unavailable';
 for(const {path,data:d} of docs){
  const section=node('section','',content);
  node('h3',d.backend.potential.toUpperCase()+' · '+d.backend.engine.toUpperCase(),section);
  node('p',path,section).className='muted';
  const status=node('p',d.status==='complete'?'Completed':'Not converged. Do not use as a converged energy reference.',section);
  if(d.status!=='complete')status.className='warn';
  const list=node('dl','',section);list.className='metrics';
  for(const [label,value] of [
   ['Method',d.method.kind==='minimize'?d.relaxation?.algorithm||'Minimization':'Single-point'],
   ['Atoms',fmt(d.atom_count)],['Initial total energy (eV)',fmt(d.initial_energy_eV)],
   ['Final total energy (eV)',fmt(d.final_energy_eV)],['Energy per atom (eV)',fmt(d.energy_per_atom_eV)],
   ['Maximum mobile force (eV/Å)',fmt(d.max_force_eV_A)],['Volume (Å³)',fmt(d.volume_A3)],
   ['Pressure (bar)',fmt(d.pressure_bar)]]){
   const div=node('div','',list);node('dt',label,div);node('dd',value,div);
  }
  if(d.relaxation)node('p','Force target: '+fmt(d.relaxation.target_fmax_eV_A)+' eV/Å. Achieved: '+fmt(d.relaxation.achieved_fmax_eV_A)+' eV/Å.',section);
  const details=node('details','',section);node('summary','Model and runtime provenance',details);node('pre',JSON.stringify(d.backend,null,2),details);
 }
 if(docs.length>1)node('p','Each record uses its own model reference. Absolute energies from different potentials are not equivalent; use matched energy differences within each potential.',content);
 top.hidden=false;
}
root.SFMLIPView={discover,display,clear};if(typeof module!=='undefined')module.exports=root.SFMLIPView;
})(globalThis);
