'use strict';
(function(){
const K=window.SFKnowledge,$=id=>document.getElementById(id),make=(tag,text)=>{const n=document.createElement(tag);if(text!=null)n.textContent=text;return n};
const names={sgc_calibration:'SGC calibration',sgc_known:'Known Δμ',canonical:'Canonical MC',csro:'Chemical short-range order',neb:'NEB barrier',gc_reference:'GC bulk reference'};
let rows=[];
function render(){
 const query=$('search').value.trim().toLowerCase(),kind=$('kind').value;
 const level=$('confidence').value;
 const counts=[0,0,0,0];for(const r of rows)counts[K.confidence(r).level]++;
 $('confidence-counts').replaceChildren(...counts.map((n,i)=>{const b=make('button',n+' · '+['Archival','Exploratory','Screened','Confirmed'][i]);b.className='confidence-count';b.dataset.level=i;b.setAttribute('aria-pressed',String(level===String(i)));b.onclick=()=>{$('confidence').value=level===String(i)?'':String(i);render()};return b}));
 const filtered=rows.filter(r=>(!kind||r.kind===kind)&&(!level||K.confidence(r).level===Number(level))&&(!query||JSON.stringify(r).toLowerCase().includes(query)));
 $('list').replaceChildren();
 if(!filtered.length){const p=make('p',rows.length?'No matching records.':'No records yet. Open Analyze Results and inspect a verified MC or NEB run, or calculate CSRO.');p.className='library-empty';$('list').append(p);}
 for(const r of filtered){
  const o=r.observations,model=r.model,system=r.system,d=make('details');d.className='library-entry';
  const elements=[...new Set(Object.values(system.typeMap??{}))].filter(Boolean).join('–')||'Unmapped species';
  const temp=Number.isFinite(o.temperature_K)?' · '+o.temperature_K+' K':'';
  const intentName=({discovery:'Δμ discovery',targeted_exploration:'Targeted composition exploration',fixed_mu:'Fixed Δμ sampling',calibration:'SGC calibration'})[o.study_intent];
  const summary=make('summary',(intentName??names[r.kind])+' · '+elements+temp),evidence=K.confidence(r),chip=make('span',evidence.label);chip.className='confidence-chip';chip.dataset.level=evidence.level;summary.append(chip);d.append(summary);
  const fp=Object.keys(model.fingerprints??{}).length;
  d.append(make('p',(model.pair_style||model.family||'Unknown energy model')+' · '+(system.geometry||'Unspecified geometry')+' · '+r.quality.replaceAll('_',' ')));
  d.append(make('p',fp?fp+' input fingerprints recorded':'Legacy record: energy model not fingerprinted; not eligible for automatic reuse.'));
  d.append(make('p',evidence.reason));
  if(['sgc_known','sgc_calibration'].includes(r.kind))d.append(make('p',evidence.level===0?'Archival only.':evidence.level===1?'Exploratory sweep guidance only, subject to exact input compatibility.':'May seed calibration or guide discovery, subject to exact input compatibility.'));
  if(r.kind==='sgc_known')d.append(make('p','Δμ (eV): '+JSON.stringify(o.delta_mu_eV)+' · Late composition (at.%): '+Object.entries(o.late_composition_at_percent??{}).map(([k,v])=>(system.typeMap?.[k]??k)+' '+(Number.isFinite(v.mean)?v.mean.toFixed(2):'—')).join(', ')));
  if(r.kind==='sgc_known'&&o.correlated_sampling?.diagnostics)d.append(make('p','Correlated sampling (final half): '+Object.entries(o.correlated_sampling.diagnostics).map(([k,v])=>(system.typeMap?.[k]??k)+' · min ESS '+(Number.isFinite(v.min_ess)?v.min_ess.toFixed(1):'—')+' · R̂ '+(Number.isFinite(v.rhat)?v.rhat.toFixed(3):'—')+' · MCSE '+(Number.isFinite(v.correlated_standard_error)?(100*v.correlated_standard_error).toFixed(3)+' pp':'—')).join('; ')));
  if(r.kind==='sgc_calibration')d.append(make('p','Δμ (eV): '+JSON.stringify(o.delta_mu_eV)+' · Target fractions: '+JSON.stringify(o.target_fractions)));
  if(r.kind==='gc_reference')d.append(make('p','E₀: '+o.E0_eV+' eV · μ: '+o.mu_eV+' eV · '+o.concentration+' '+o.unit+' · '+o.site_family+' · '+o.gc_sampling));
  if(r.kind==='neb')d.append(make('p','Forward: '+o.forward_barrier_eV+' eV · Reverse: '+o.reverse_barrier_eV+' eV'));
  d.append(make('pre',JSON.stringify(r,null,2)));
  const b=make('button','Remove record');b.className='ra-button';b.onclick=async()=>{if(!confirm('Remove this local record?'))return;try{await K.remove(r.id);await load()}catch(e){$('status').textContent=e.message}};d.append(b);$('list').append(d);
 }
}
async function load(){try{rows=await K.all();window.SFIsothermView.render(rows,$('isotherms'));$('status').textContent=rows.length+' local record'+(rows.length===1?'':'s');render()}catch(e){$('status').textContent='Library unavailable: '+e.message;}}
$('kind').onchange=render;$('confidence').onchange=render;$('search').oninput=render;
$('export').onclick=async()=>{try{const blob=new Blob([JSON.stringify({schema:K.librarySchema,records:await K.all()},null,2)+'\n'],{type:'application/json'}),a=make('a');a.href=URL.createObjectURL(blob);a.download='simsForge-knowledge.json';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}catch(e){$('status').textContent=e.message}};
$('import').onchange=async()=>{const f=$('import').files[0];if(!f)return;try{if(f.size>50*1024*1024)throw Error('Library import exceeds 50 MiB.');const n=await K.importRecords(await f.text());await load();$('status').textContent='Imported '+n+' records (duplicates merged). '+rows.length+' local records.';}catch(e){$('status').textContent='Import failed: '+e.message}finally{$('import').value=''}};
load();
})();

