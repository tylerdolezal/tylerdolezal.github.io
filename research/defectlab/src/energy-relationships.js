/* Stoichiometric relationships between independently minimized configurations. */
(function(root){
'use strict';
const kinds={insertion:'Solution / insertion energy',adsorption:'Adsorption energy',segregation:'Segregation energy',gb:'Grain boundary energy',surface:'Surface energy',dissociation:'Dissociation energy',custom:'Custom weighted energy'};
const keys=(...rs)=>[...new Set(rs.flatMap(r=>Object.keys(r.counts)))];
const count=(r,e)=>r.counts[e]||0;
function terms(rows,spec){
 const get=id=>{const r=rows.find(r=>r.id===id);if(!r)throw Error('Select all required configurations.');return r};
 const w={};const add=(r,v)=>{w[r.id]=(w[r.id]||0)+v};
 let den=1,unit='eV',area=null;
 if(spec.kind==='custom'){
  for(const [id,v] of Object.entries(spec.weights||{})){if(!Number.isFinite(v))throw Error('Enter finite coefficients.');if(v)add(get(id),v)}
  den=Number(spec.denominator);unit=spec.areaUnits?'J/m²':'eV';
 }else if(['gb','surface'].includes(spec.kind)){
  const a=get(spec.a),b=get(spec.b);
  if(a.id===b.id)throw Error('Choose different interface and bulk configurations.');
  if(a.geometry&&a.geometry!==(spec.kind==='gb'?'bicrystal':'slab'))throw Error('Choose a '+(spec.kind==='gb'?'bicrystal':'surface slab')+' configuration.');
  if(b.geometry&&b.geometry!=='bulk')throw Error('Choose a bulk reference.');
  const f=a.atom_count/b.atom_count;
  if(keys(a,b).some(e=>Math.abs(count(a,e)-f*count(b,e))>1e-7))throw Error('Interface and bulk must have matching composition fractions; use a custom reservoir expression otherwise.');
  if(!['x','y','z'].includes(spec.axis)||!Number.isSafeInteger(spec.interfaces)||spec.interfaces<1)throw Error('Specify the interface normal and number of interfaces.');
  if(spec.kind==='gb'&&a.boundary&&!a.boundary.every(x=>x==='p'))throw Error('Nonperiodic grain boundary cells also contain free surfaces; use a custom expression.');
  if(spec.kind==='surface'&&a.boundary&&(a.boundary['xyz'.indexOf(spec.axis)]==='p'&&a.geometry!=='slab'))throw Error('Specify the slab surface normal.');
  add(a,1);add(b,-f);area={id:a.id,axis:spec.axis,interfaces:spec.interfaces};unit='J/m²';
  if(a.final_box_lengths_A){den=spec.interfaces*a.final_box_lengths_A.filter((_,i)=>i!=='xyz'.indexOf(spec.axis)).reduce((p,v)=>p*v,1)}else den=null;
 }else if(spec.kind==='dissociation'){
  const mol=get(spec.a),atom=get(spec.b),species=keys(mol,atom).filter(e=>count(mol,e)||count(atom,e));
  if(species.length!==1||mol.atom_count!==2||atom.atom_count!==1||count(mol,species[0])!==2||count(atom,species[0])!==1)throw Error('Select a homonuclear diatomic molecule and one isolated atom of the same species.');
  add(atom,2);add(mol,-1);
 }else if(['insertion','adsorption','segregation'].includes(spec.kind)){
  const a=get(spec.a),b=get(spec.b);
  const delta=(x,y)=>{const changes=keys(x,y).map(e=>[e,count(x,e)-count(y,e)]).filter(([,n])=>n!==0);if(changes.length!==1||changes[0][1]<=0)throw Error('The decorated and clean configurations must differ only by added atoms of one species.');return changes[0]};
  const [species,n]=delta(a,b);add(a,1/n);add(b,-1/n);unit='eV / added atom';
  if(spec.kind==='segregation'){
   const c=get(spec.c),d=get(spec.d),[e,m]=delta(c,d);if(e!==species)throw Error('Both insertion pairs must add the same species.');add(c,-1/m);add(d,1/m);
  }else{
   const c=get(spec.c);if(count(c,species)!==c.atom_count)throw Error('Choose a pure '+species+' reservoir (atom, molecule or bulk).');add(c,-1/c.atom_count);
  }
 }else throw Error('Unknown energy relationship.');
 if(!Object.values(w).some(x=>x!==0))throw Error('Choose distinct energy terms.');
 if(den!==null&&(!Number.isFinite(den)||den<=0))throw Error('Normalization must be positive.');
 const balance={};for(const [id,v] of Object.entries(w))for(const [e,n] of Object.entries(get(id).counts))balance[e]=(balance[e]||0)+v*n;
 return {weights:w,denominator:den,unit,area,balance,balanced:Object.values(balance).every(n=>Math.abs(n)<1e-7)};
}
function evaluate(rows,spec){
 const t=terms(rows,spec);if(t.denominator===null)throw Error('Final relaxed cell dimensions are unavailable; use a custom relationship with your measured area.');
 let energy=0;for(const [id,v] of Object.entries(t.weights)){if(!v)continue;const r=rows.find(x=>x.id===id);if(r.status!=='converged'||!Number.isFinite(r.energy_eV))throw Error('Every used configuration must be converged.');energy+=v*r.energy_eV}
 return {...t,value:energy/t.denominator*(t.unit==='J/m²'?16.02176634:1)};
}
function editor(host,rows,saved,{preview=false,onChange=()=>{}}={}){
 const node=(tag,txt,parent)=>{const el=document.createElement(tag);if(txt!=null)el.textContent=txt;if(parent)parent.append(el);return el};
 const btn=(p,label,fn)=>{const b=node('button',label,p);b.type='button';b.className='button secondary';b.onclick=fn;return b};
 const form=node('div',null,host);form.style.cssText='display:grid;gap:10px;margin:12px 0';
 const select=(p,label,options)=>{const l=node('label',label,p),s=node('select',null,l);s.style.cssText='display:block;max-width:100%;width:100%';for(const [v,t] of options){const o=node('option',t,s);o.value=v}return s};
 const input=(p,label,type,value)=>{const l=node('label',label,p),i=node('input',null,l);i.type=type;i.value=value;i.style.cssText='display:block;max-width:100%;width:100%';if(type==='number')i.step='any';return i};
 const kind=select(form,'Relationship',Object.entries(kinds)),name=input(form,'Name','text',''),fields=node('div',null,form);fields.style.cssText='display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:10px';
 const output=node('p','',form),list=node('div',null,host);
 let controls={},weights={};
 const choices=[['','Choose configuration'],...rows.map(r=>[r.id,r.label+' · '+r.atom_count+' atoms'])];
 function build(){
  fields.replaceChildren();controls={};weights={};const k=kind.value;
  const labels=k==='custom'?[]:k==='gb'||k==='surface'?['Interface / slab','Bulk reference']:k==='dissociation'?['Diatomic molecule','Isolated atom']:k==='segregation'?['Decorated interface','Clean interface','Decorated bulk','Clean bulk']:['Decorated structure','Clean structure','Pure added-species reservoir'];
  labels.forEach((l,i)=>controls['abcd'[i]]=select(fields,l,choices));
  if(k==='gb'||k==='surface'){controls.axis=select(fields,'Interface normal',[['x','X'],['y','Y'],['z','Z']]);controls.axis.value=k==='gb'?'y':'z';controls.interfaces=input(fields,'Number of interfaces','number',2)}
  if(k==='custom'){for(const r of rows)weights[r.id]=input(fields,r.label+' coefficient','number',0);controls.denominator=input(fields,'Normalization (atom count or area Å²)','number',1);controls.areaUnits=select(fields,'Output units',[['no','eV / normalized entity'],['yes','J/m²']])}
  refresh();
 }
 function spec(){const v={kind:kind.value,name:name.value.trim()||kinds[kind.value]};for(const [k,c] of Object.entries(controls))v[k]=['denominator','interfaces'].includes(k)?Number(c.value):k==='areaUnits'?c.value==='yes':c.value;if(kind.value==='custom')v.weights=Object.fromEntries(Object.entries(weights).map(([id,i])=>[id,i.value.trim()?Number(i.value):NaN]));return v;}
 function describe(s){const t=preview?terms(rows,s):evaluate(rows,s);return (preview?'':t.value.toPrecision(8)+' '+t.unit+' · ')+(t.balanced?'Elemental balance verified':'Unbalanced: '+JSON.stringify(t.balance))+(t.area?' · '+t.area.interfaces+' interface(s), '+t.area.axis.toUpperCase()+' normal; relaxed area':'')}
 function refresh(){try{output.textContent=describe(spec())}catch(e){output.textContent=e.message}}
 function draw(){list.replaceChildren();for(const [i,s] of saved.entries()){const item=node('div',null,list);item.style.cssText='padding:12px;margin:8px 0;border:1px solid #dbe2e9;border-radius:8px;display:flex;flex-wrap:wrap;align-items:center;gap:10px';let info;try{info=describe(s)}catch(e){info=e.message}node('span',s.name+' · '+info,item);btn(item,'Remove',()=>{saved.splice(i,1);draw();onChange()})}}
 kind.onchange=build;form.addEventListener('input',refresh);form.addEventListener('change',refresh);btn(form,'Save relationship',()=>{try{const s=spec();describe(s);saved.push(s);draw();onChange()}catch(e){output.textContent=e.message}});build();draw();
}
const api={kinds,terms,evaluate,editor};root.SFEnergyRelationships=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
