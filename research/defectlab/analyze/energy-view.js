/* Energy comparison results are raw total energies, not formation energies. */
(function(root){
'use strict';
const byId=id=>document.getElementById(id),node=(tag,text,parent)=>{const el=document.createElement(tag);if(text!=null)el.textContent=text;if(parent)parent.append(el);return el};
const finite=x=>typeof x==='number'&&Number.isFinite(x);
function validate(d){
 if(d?.schema!=='simsforge.energy-comparison-results.v1'||d.reference!=='C001'||!Array.isArray(d.cases)||d.cases.length<2||d.cases.length>80)throw Error('Invalid energy comparison summary.');
 for(const [i,r] of d.cases.entries()){
  if(r.id!=='C'+String(i+1).padStart(3,'0')||typeof r.label!=='string'||!['converged','nonconverged','failed','running','pending'].includes(r.status)||!Number.isSafeInteger(r.atom_count)||r.atom_count<1||!r.counts||Object.entries(r.counts).some(([e,n])=>!/^[A-Z][a-z]?$/.test(e)||!Number.isSafeInteger(n)||n<0)||Object.values(r.counts).reduce((v,n)=>v+n,0)!==r.atom_count)throw Error('Invalid configuration record in comparison.');
  if(r.status==='converged'&&!finite(r.energy_eV))throw Error('Converged record missing energy.');
 }
 return d;
}
async function discover(files){const out=[];for(const f of files.filter(x=>x.name==='energy-comparison.json')){if(f.size>4*1024*1024)throw Error('Comparison summary too large.');out.push({name:f.webkitRelativePath||f.resultsRelativePath||f.name,doc:validate(JSON.parse(await f.text()))})}return out}
function differences(doc){const ref=doc.cases[0],species=[...new Set(doc.cases.flatMap(r=>Object.keys(r.counts)))].sort();
 return doc.cases.map(r=>({...r,deltaN:Object.fromEntries(species.map(e=>[e,(r.counts[e]||0)-(ref.counts[e]||0)]).filter(([,n])=>n)),delta:r.status==='converged'&&ref.status==='converged'?r.energy_eV-ref.energy_eV:null}))}
function corrected(row,mu){return !finite(row.delta)||Object.keys(row.deltaN).some(e=>!finite(mu[e]))?null:row.delta-Object.entries(row.deltaN).reduce((s,[e,n])=>s+n*mu[e],0)}
function csv(rows,mu){const quote=x=>'"'+String(x??'').replaceAll('"','""')+'"';return [['ID','Configuration','Status','Atoms','Total energy (eV)','Delta E (eV)','Delta N','Reservoir corrected delta E (eV)','Chemical potentials (eV/atom)','Force norm (eV/A)','Pressure (bar)'],...rows.map(r=>[r.id,r.label,r.status,r.atom_count,r.energy_eV,r.delta,JSON.stringify(r.deltaN),corrected(r,mu),JSON.stringify(mu),r.force_norm_eV_A,r.pressure_bar])].map(r=>r.map(quote).join(',')).join('\n')+'\n'}
function evaluateRelationship(rows,weights,denominator=1,areaUnits=false){
 if(!finite(denominator)||denominator<=0)throw Error('Normalization must be positive.');
 const terms=rows.filter(r=>weights[r.id]!==undefined&&weights[r.id]!==0);
 if(!terms.length||terms.some(r=>!finite(weights[r.id])||r.status!=='converged'||!finite(r.energy_eV)))throw Error('Select converged configurations and finite coefficients.');
 const balance={};let energy=0;
 for(const r of terms){const w=weights[r.id];energy+=w*r.energy_eV;for(const [e,n] of Object.entries(r.counts))balance[e]=(balance[e]||0)+w*n;}
 return {weights:{...weights},denominator,unit:areaUnits?'J/m²':'eV',value:energy/denominator*(areaUnits?16.02176634:1),balance,balanced:Object.values(balance).every(n=>Math.abs(n)<1e-7)};
}
function relationships(rows,card){
 const saved=[],section=node('section',null,card);node('h3','Energy relationships',section);
 node('p','Combine converged configuration energies without rerunning simulations. Coefficients multiply total energies. For a bulk reference use −Ninterface/Nbulk; for O₂ use −0.5 per inserted oxygen. Normalize by atom count or total interface area as appropriate.',section);
 const name=node('input',null,section);name.placeholder='Relationship name';name.value='Custom energy relationship';
 const fields=node('div',null,section),inputs={};
 for(const r of rows){const label=node('label',r.id+' · '+r.label+' ('+r.atom_count+' atoms) ',fields);label.style.display='block';const input=node('input',null,label);input.type='number';input.step='any';input.value='0';input.disabled=r.status!=='converged';inputs[r.id]=input;}
 const label=node('label','Normalization denominator ',section),den=node('input',null,label);den.type='number';den.step='any';den.value='1';
 const units=node('select',null,section);for(const [v,t] of [['energy','eV (or eV per normalized entity)'],['area','J/m² (denominator in Å²)']]){const o=node('option',t,units);o.value=v;}
 const result=node('p',null,section),list=node('div',null,section);
 const compute=()=>evaluateRelationship(rows,Object.fromEntries(Object.entries(inputs).map(([id,input])=>[id,input.value.trim()?Number(input.value):NaN])),Number(den.value),units.value==='area');
 const refresh=()=>{try{const q=compute();result.textContent=q.value.toPrecision(9)+' '+q.unit+' · '+(q.balanced?'Elemental balance verified':'Unbalanced: '+JSON.stringify(q.balance)+'; reservoir terms may be missing.');}catch(e){result.textContent=e.message;}};
 section.addEventListener('input',refresh);section.addEventListener('change',refresh);
 const add=node('button','Save relationship',section);add.type='button';add.className='button';add.onclick=()=>{try{const q={name:name.value.trim()||'Energy relationship',...compute()};saved.push(q);node('p',q.name+': '+q.value.toPrecision(9)+' '+q.unit+(q.balanced?'':' · unbalanced'),list);refresh();}catch(e){result.textContent=e.message;}};
 const exp=node('button','Export relationships JSON',section);exp.type='button';exp.className='button';exp.onclick=()=>download('energy-relationships.json',JSON.stringify({schema:'simsforge.energy-relationships.v1',relationships:saved,cases:rows},null,2),'application/json');refresh();
}
function clear(){byId('energyOutput').hidden=true;byId('energyContent').replaceChildren()}
function download(name,content,type){const u=URL.createObjectURL(new Blob([content],{type})),a=document.createElement('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)}
function display(sets){
 const host=byId('energyContent');host.replaceChildren();byId('energyOutput').hidden=false;
 for(const {name,doc} of sets){
  const rows=differences(doc),changed=[...new Set(rows.flatMap(r=>Object.keys(r.deltaN)))].sort(),mu={};
  const card=node('div',null,host);card.style.marginBottom='24px';
  if(sets.length>1)node('h3',name,card);
  const ok=rows.filter(r=>r.status==='converged').length,health=node('p',(ok===rows.length?'♥ ':'♡ ')+ok+' / '+rows.length+' relaxations passed the requested tolerances.',card);health.style.color=ok===rows.length?'#236853':ok?'#926527':'#a13333';
  node('p','Reference: '+rows[0].label+' · '+(doc.settings?.relax==='iso'?'Zero-pressure isotropic cell relaxation':'Fixed cell relaxation')+' · '+(doc.energy_model?.pair_style||'LAMMPS')+'.',card);
  if(doc.projectStage){const p=node('p','Project: '+String(doc.projectStage.projectTitle||'')+' · '+String(doc.projectStage.stageTitle||''),card);if(typeof doc.projectStage.projectId==='string'){const a=node('a','Return to project for scientific review',p);a.href='../projects/index.html?project='+encodeURIComponent(doc.projectStage.projectId)}}
  const scroll=node('div',null,card);scroll.className='batch-table';const table=node('table',null,scroll),thead=node('thead',null,table),tr=node('tr',null,thead);
  for(const h of ['Configuration','Atoms / ΔN','Status','Total energy (eV)','ΔE (eV)','Corrected ΔE (eV)','Force norm (eV/Å)'])node('th',h,tr);
  const body=node('tbody',null,table),cells=[];
  const number=x=>finite(x)?new Intl.NumberFormat(undefined,{maximumSignificantDigits:10,useGrouping:false}).format(x):'—';
  for(const r of rows){const tr=node('tr',null,body);node('td',r.label+(r.id===doc.reference?' (reference)':''),tr);node('td',String(r.atom_count)+' · '+(Object.entries(r.deltaN).map(([e,n])=>e+' '+(n>0?'+':'')+n).join(', ')||'No change'),tr);const state=node('td',r.status,tr);state.title=r.error||r.stopping_criterion||'';node('td',number(r.energy_eV),tr);node('td',number(r.delta),tr);cells.push(node('td','—',tr));node('td',number(r.force_norm_eV_A),tr)}
  node('p','ΔE = E(configuration) − E(reference). A difference between unequal atom populations is not a formation or insertion energy without a reservoir reference. Failed and nonconverged cases are excluded from energy differences.',card);
  const refresh=()=>rows.forEach((r,i)=>cells[i].textContent=number(corrected(r,mu)));refresh();
  if(changed.length){
   const details=node('details',null,card);node('summary','Optional chemical-potential correction',details);
   node('p','Enter chemical potentials in eV per atom, using the same potential and your chosen reservoir. Corrected ΔE = ΔE − Σ ΔNᵢμᵢ. No reservoir is assumed.',details);
   const fields=node('div',null,details);fields.style.cssText='display:grid;grid-template-columns:repeat(auto-fit,minmax(130px,1fr));gap:12px;margin:10px 0';
   for(const e of changed){const label=node('label','μ('+e+') (eV/atom)',fields),input=node('input',null,label);input.type='number';input.step='any';input.style.cssText='display:block;width:100%;padding:8px;border:1px solid #c9d4dc;border-radius:6px';input.oninput=()=>{if(input.value.trim()&&finite(Number(input.value)))mu[e]=Number(input.value);else delete mu[e];refresh()}}
  }
  relationships(rows,card);
  const actions=node('div',null,card);actions.style.cssText='display:flex;flex-wrap:wrap;gap:10px;margin-top:16px';for(const [label,fn] of [['CSV results',()=>download('energy-comparison-analysis.csv',csv(rows,mu),'text/csv')],['Full analysis JSON',()=>download('energy-comparison-analysis.json',JSON.stringify({schema:'simsforge.energy-comparison-analysis.v1',summary:doc,chemical_potentials_eV:mu,cases:rows.map(r=>({...r,corrected_delta_eV:corrected(r,mu)}))},null,2),'application/json')]]){const b=node('button',label,actions);b.className='button';b.style.border='0';b.onclick=fn}
 }
}
root.SFEnergyView={validate,discover,differences,corrected,csv,evaluateRelationship,display,clear};if(typeof module!=='undefined')module.exports=root.SFEnergyView;
})(globalThis);
