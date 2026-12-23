(function(root){
'use strict';
const kinds={gb:['Grain boundary energy','Grain boundary type'],surface:['Surface energy','Surface orientation'],adsorption:['Adsorption energy','Initial adsorption site'],insertion:['Solution / insertion energy','Configuration'],segregation:['Segregation energy','Segregation site / grain boundary'],dissociation:['Dissociation energy','Molecule'],custom:['Custom energy','Relationship']};
const composition=r=>Object.entries(r?.counts??{}).filter(([,n])=>n>0).sort(([a],[b])=>a.localeCompare(b)).map(([e,n])=>e+':'+(n/r.atom_count).toPrecision(10)).join('|');
const normalizedLabel=s=>String(s??'').replace(/\s+copy\b/gi,'').trim();
function grouped(rows,specs){
 const by=id=>rows.find(r=>r.id===id);
 const results=specs.map((spec,i)=>{let value;try{value=root.SFEnergyRelationships.evaluate(rows,spec);if(!value.balanced)throw Error('Elemental balance not verified.');}catch(e){value={error:e.message};}
  const a=by(spec.a),b=by(spec.b),c=by(spec.c),d=by(spec.d),kind=spec.kind,labels=kinds[kind]??['Energy relationship','Configuration'];
  const solute=a&&b?Object.keys(a.counts).find(e=>(a.counts[e]||0)>(b.counts[e]||0)):'';
  let label=normalizedLabel(a?.label)||spec.name||'Relationship '+(i+1),unit=value.unit||(['gb','surface'].includes(kind)?'J/m²':['adsorption','insertion','segregation'].includes(kind)?'eV / added atom':'eV');
  let key=[kind,unit];
  let context='';
  if(['gb','surface'].includes(kind)){
   key.push(composition(a),a?.parent,a?.relax,b?.id,spec.interfaces);context=[Object.keys(a?.counts??{}).join('–'),a?.parent,b?.label?'bulk reference: '+b.label:''].filter(Boolean).join(' · ');
   label=label.replace(/^.*?\bbcc[- ]|^.*?\bfcc[- ]|^.*?\bhcp[- ]/i,'').replace(/sigma/ig,'Σ').replace(/^(\w+)\s+(\d{3})\s+slab.*$/,'($2)');
  }else if(['adsorption','insertion','segregation'].includes(kind)){
   const host=normalizedLabel(b?.label);const ref=kind==='segregation'?[c?.id,d?.id]:[composition(c),c?.atom_count,Number.isFinite(c?.energy_eV)?(c.energy_eV/c.atom_count).toFixed(7):c?.id];
   key.push(solute,composition(b),a?.parent,a?.relax,...ref);
   if(kind==='adsorption'){
    key.push(host,b?.atom_count,(b?.final_box_lengths_A??[]).map(x=>Number(x).toFixed(4)).join(','));
    const match=String(a?.label||'').match(/\(([^()]+)\)\s*$/);
    label=match?match[1]:'Site not specified';
   }
   context=[solute?'Added species: '+solute:'',kind==='adsorption'?host:'',kind==='segregation'?'bulk insertion reference: '+(c?.label||'unknown'):c?.label?'reservoir: '+normalizedLabel(c.label):''].filter(Boolean).join(' · ');
  }else if(kind==='dissociation'){key.push(composition(a));context=composition(a).split(':')[0];}
  else key.push(i); // custom normalizations are not inherently comparable
  return {spec,...value,unit,kind,label,caseLabel:a?.label??spec.name??'',id:a?.id??'—',refs:[spec.b,spec.c,spec.d].filter(Boolean).join(', '),groupKey:JSON.stringify(key),title:labels[0],axis:labels[1],context};
 });
 const groups=new Map();for(const r of results){if(!groups.has(r.groupKey))groups.set(r.groupKey,{title:r.title,axis:r.axis,unit:r.unit,context:r.context,items:[]});groups.get(r.groupKey).items.push(r);}
 return {results,groups:[...groups.values()]};
}
function draw(into,rows,specs){
 const S=root.SFScientificView,{node,table,fmt,button}=S, data=grouped(rows,specs);
 into.replaceChildren();
 if(!data.results.length){node('p','No energy relationships were defined. Expand the relationship editor to calculate physical observables from converged cases.',into);return data.results;}
 for(const [i,g] of data.groups.entries()){
  const box=node('section',null,into);box.className='energy-group';box.style.cssText='border-top:1px solid #dbe2e9;padding:20px 0 12px';
  node('h3',g.title,box);if(g.context)node('p',g.context,box);
  const valid=g.items.filter(r=>!r.error&&Number.isFinite(r.value));
  const labels=g.items.map(r=>r.label+' · '+r.id),content=node('div',null,box);
  if(valid.length>1)content.className='sf-observable-grid';
  if(valid.length>1)S.plot(content,{title:g.title+' by '+g.axis.toLowerCase(),xLabel:g.axis,yLabel:g.title+' ('+g.unit+')',zero:true,categories:labels,series:[{name:g.title,points:g.items.map((r,j)=>({x:j,y:r.error?NaN:r.value}))}],filename:'energy-'+g.items[0].kind+'-'+(i+1)+'.svg'});
  table(content,[g.axis,'Case','Value ('+g.unit+')','Reference cases','Status'],g.items.map(r=>[r.label,r.id,fmt(r.value,11),r.refs||'—',r.error||'Balanced, converged']),g.title);
 }
 const headers=['Observable','Category','Configuration','Case','Reference cases','Value','Units','Status'];
 button(into,'Export observable table CSV',()=>S.download('energy-observables.csv',S.csv([headers,...data.results.map(r=>[r.title,r.label,r.caseLabel,r.id,r.refs,r.value,r.unit,r.error||'Balanced, converged'])]),'text/csv'));
 return data.results;
}
function scanner(into,set,computed){
 const S=root.SFScientificView,{node,table,fmt,button}=S;
 const sec=node('section',null,into);node('h3','Adsorption site scanner',sec);
 node('p','Compare near-degenerate energies with the corresponding relaxed local atomic geometry. Initial input coordinates are needed to measure lateral migration and vertical relaxation. Existing jobs can supply their original extracted job folder.',sec);
 const controls=node('div',null,sec);controls.style.cssText='display:flex;flex-wrap:wrap;align-items:end;gap:12px';
 const field=(label,value,step)=>{const l=node('label',label+' ',controls),e=node('input',null,l);e.type='number';e.value=value;e.step=step;e.min=step;e.style.width='100px';return e;};
 const et=field('Energy tolerance (eV/atom)',0.001,0.000001),gt=field('Geometry tolerance (Å)',0.12,0.01);
 const label=node('label','Original job folder ',controls),file=node('input',null,label);file.type='file';file.webkitdirectory=true;file.multiple=true;
 const msg=node('p','',sec),holder=node('div',null,sec);let originals=new Map(),request=0;
 const run=async()=>{const id=++request;holder.replaceChildren();const energyTol=Number(et.value),tol=Number(gt.value);
  if(!et.value||!gt.value||!Number.isFinite(energyTol)||energyTol<=0||!Number.isFinite(tol)||tol<=0||tol>.3){msg.textContent='Choose positive tolerances; geometry tolerance must not exceed 0.30 Å.';return;}
  const rs=computed();if(!rs.some(r=>r.spec.kind==='adsorption')){msg.textContent='No adsorption relationships are defined.';return;}
  msg.textContent='Reading atomic configurations…';
  try{
   const result=await root.SFAdsorptionScan.scan(set,rs,{originals,energyTol,tol});if(id!==request)return;
   msg.textContent='Matched '+result.entries.filter(x=>!x.error).length+' / '+result.entries.length+' adsorption configurations; '+result.pairs.length+' compatible final-geometry comparisons.';
   const coord=p=>p?.map(x=>fmt(x,7)).join(', ')??'—';
   table(holder,['Initial configuration','Initial site coordinates (Å)','Final coordinates (Å)','Lateral Δr (Å)','Normal Δr (Å)','Geometry status'],result.entries.map(r=>[r.label,coord(r.migration?.initial),coord(r.final),fmt(r.migration?.lateral),fmt(r.migration?.normal),r.error||r.initialError||(r.migration?.lateral>.5?'Lateral migration > 0.5 Å':'Lateral shift ≤ 0.5 Å')]),'Initial to final adsorption geometry');
   if(result.pairs.length){
    table(holder,['Cases','|ΔE| (eV/added atom)','Local vector residual (Å)','Interpretation'],result.pairs.map(p=>[p.a+' / '+p.b,fmt(p.energyDifference,9),fmt(p.residual,6),p.nearEnergy?(p.equivalent?'Near-degenerate; matching local geometry':'Near-degenerate; distinct or unresolved local geometry'):(p.equivalent?'Matching local geometry; energy differs':'Distinct or unresolved local geometry')]),'Pairwise adsorption comparison');
   }else node('p','No pair has verified matching clean host geometry and reservoir. Comparisons are withheld rather than mixing unrelated surfaces.',holder);
   node('p','Local matching uses minimum-image displacement and species-matched host vectors within 4 Å, allowing in-plane reflection/rotation. A match supports local geometric equivalence within tolerance; it does not establish an identical global energy minimum or full crystallographic symmetry. Initial site names are seeds, not final site assignments.',holder);
   button(holder,'Export site scan JSON',()=>S.download('adsorption-site-scan.json',JSON.stringify({schema:'simsforge.adsorption-site-scan.v1',exportId:set.doc.exportId,energyTolerance_eV:energyTol,geometryTolerance_A:tol,...result},null,2),'application/json'));
  }catch(e){if(request===id)msg.textContent=e.message;}
 };
 file.onchange=async()=>{const token=++request;msg.textContent='Checking originating job export…';try{const matched=await root.SFAdsorptionScan.originalFiles([...file.files],set.doc);if(token!==request)return;originals=matched;await run();}catch(e){if(token===request)msg.textContent=e.message;}};
 et.onchange=gt.onchange=run;button(controls,'Scan sites',run);run();
 return run;
}
root.SFEnergyDashboard={grouped,draw,scanner};if(typeof module!=='undefined')module.exports=root.SFEnergyDashboard;
})(globalThis);
