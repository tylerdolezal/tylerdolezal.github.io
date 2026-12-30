const $=id=>document.getElementById(id),G=DLGeometry,slabLab=document.documentElement.dataset.lab==='slab',labKey=slabLab?'slablab':'standard',labName=slabLab?'slabLab':'crystalLab';let composition={Ni:100},model=null,timer,yaw=.35,pitch=.25,zoom=1,drag=null;const colors=['#79b3d0','#dfa061','#63b8a2','#b39acb','#d67c79','#b6c87b','#e1a8c4','#b0b9c7'];function el(tag,text,parent){let x=document.createElement(tag);x.textContent=text;parent.append(x);return x;}let ordered=[],order=100;
let referenceKey=null;
function updateReference(force=false){
 const parent=$('parent').value, proto=$('prototype').value;
 const element=proto?ordered[0]:Object.keys(composition)[0];
 const key=parent+'|'+(element||'');
 const ref=DLReferenceElements[parent]?.[element];
 const phase=PolyLabElements.option(parent,element);
 const defaults={FCC:3.52,BCC:2.866,HCP:2.95};
 if(force||key!==referenceKey){
  $('a').value=ref?.[0]??phase?.a??defaults[parent];
  $('ratio').value=parent==='HCP'?(ref?Number((ref[1]/ref[0]).toFixed(4)):phase?.cOverA??1.633):1;
  referenceKey=key;
 }
 $('referenceNote').textContent=element
   ?phase?'Reference: '+element+' · '+parent+'. '+phase.note+' Editable initialization parameters.'
     :ref?'Reference: '+element+' · '+parent+'. Editable initialization parameters.'
     :'No '+parent+' reference for '+element+'; generic defaults available. Editable initialization parameters.'
   :'No reference element selected; generic defaults. Editable initialization parameters.';
}
const I=slabLab?null:globalThis.SFCrystalInterstitials;
const lightInterstitials=new Set(['H','He','Li','Be','B','C','N','O','F']);
let interstitials={oct:{},tet:{}},interstitialFocus=null,interstitialPicker,interstitialControls,showInterstitialSites=new Set();
let chemistryTable,chemistryControls,phaseAlternatives,interstitialPickMode=false;
function hostSelected(symbol){return $('prototype').value?ordered.includes(symbol):Object.hasOwn(composition,symbol);}
function toggleHost(symbol){
 const proto=$('prototype').value;
 if(proto){
  const i=ordered.indexOf(symbol);
  if(i>=0)ordered.splice(i,1);
  else if(ordered.length<(proto==='L21'?3:2))ordered.push(symbol);
 }else{
  if(Object.hasOwn(composition,symbol))delete composition[symbol];
  else composition[symbol]=0;
  prepareComposition();
 }
}
function renderInterstitialPicker(){
 if(!I)return;
 interstitialPicker.replaceChildren();
 if(!interstitialFocus)return;
 const symbol=interstitialFocus,proto=$('prototype').value,n=proto==='L21'?3:2;
 el('label',symbol+' · Sublattice assignment',interstitialPicker);
 const group=el('div','',interstitialPicker);group.className='site-actions';group.setAttribute('role','group');group.setAttribute('aria-label',symbol+' sublattice assignment');
 for(const [family,title,active,disabled] of [['host','Substitutional',hostSelected(symbol),!!proto&&!hostSelected(symbol)&&ordered.length>=n],...I.families.map(f=>[f,I.names[f],Object.hasOwn(interstitials[f],symbol),false])]){
  const b=el('button',title,group);b.type='button';b.disabled=disabled;b.setAttribute('aria-pressed',String(active));b.onclick=()=>{
   if(family==='host')toggleHost(symbol);
   else if(Object.hasOwn(interstitials[family],symbol))delete interstitials[family][symbol];
   else interstitials[family][symbol]=Math.max(0,Math.min(1,100-Object.values(interstitials[family]).reduce((a,b)=>a+b,0)));
   chemistry();schedule();
  };
 }
 el('small','Select one or more sublattices for this element.',interstitialPicker);
}
function renderInterstitialControls(){
 if(!I)return;
 const host=interstitialControls;host.replaceChildren();
 el('h3','Interstitial alloying',host);
 el('small','Set site occupancy (%) or the number of atoms. Each family has its own capacity; unoccupied sites remain vacant.',host);
 for(const family of I.families){
  const section=el('div','',host);section.className='interstitial-family';
  const header=el('div','',section);header.className='interstitial-family-header';el('strong',I.names[family]+' sites',header);
  const show=el('button','Show sites',header);show.type='button';show.className='site-toggle';show.setAttribute('aria-pressed',String(showInterstitialSites.has(family)));show.textContent=showInterstitialSites.has(family)?'Hide sites':'Show sites';show.title=family==='oct'?'Octahedral candidates · blue':'Tetrahedral candidates · amber';
  show.onclick=()=>{if(showInterstitialSites.has(family))showInterstitialSites.delete(family);else showInterstitialSites.add(family);show.setAttribute('aria-pressed',String(showInterstitialSites.has(family)));show.textContent=showInterstitialSites.has(family)?'Hide sites':'Show sites';draw();};
  const status=el('small','Site count updates with the configuration.',section);status.id='interstitial-status-'+family;
  const keys=Object.keys(interstitials[family]);
  if(!keys.length){el('small','Select an element in the periodic table to occupy these sites.',section);continue;}
  const controls={};
  function refresh(){
   for(const e of keys){const [slider,num]=controls[e],remaining=100-keys.filter(k=>k!==e).reduce((s,k)=>s+interstitials[family][k],0);slider.max=num.max=Math.max(0,remaining);slider.value=num.value=interstitials[family][e];}
  }
  for(const e of keys){
   const row=el('div','',section);row.className='interstitial-row';el('strong',e,row);
   const slider=el('input','',row),num=el('input','',row),remove=el('button','×',row);
   slider.type='range';num.type='number';
   for(const x of [slider,num]){x.min=0;x.max=100;x.step=x===num?'any':.01;x.setAttribute('aria-label',e+' '+I.names[family]+' site occupancy (%)');}
   remove.type='button';remove.className='interstitial-remove';remove.title='Remove '+e+' from '+family+' sites';remove.setAttribute('aria-label',remove.title);
   remove.onclick=()=>{delete interstitials[family][e];chemistry();schedule();};
   controls[e]=[slider,num];
   const adjust=v=>{if(!Number.isFinite(v))return;const max=100-keys.filter(k=>k!==e).reduce((s,k)=>s+interstitials[family][k],0);interstitials[family][e]=Math.round(Math.max(0,Math.min(max,v))*1e10)/1e10;refresh();schedule();};
   slider.oninput=()=>adjust(+slider.value);num.onchange=()=>{if(num.value!=='')adjust(+num.value);refresh();};num.onkeydown=e=>{if(e.key==='Enter')num.blur();};
   const detail=el('div','',section);detail.className='interstitial-count-row';
   const count=el('small','',detail);count.id='interstitial-count-'+family+'-'+e;
   const exact=el('input','',detail);exact.id='interstitial-exact-'+family+'-'+e;exact.type='number';exact.min=0;exact.step=1;exact.disabled=true;
   exact.setAttribute('aria-label',e+' '+I.names[family]+' atom count');exact.title='Set the exact number of atoms at this site family';
   exact.onchange=()=>{const total=model?.interstitialSites?.counts[family],n=exact.valueAsNumber;if(total&&Number.isSafeInteger(n)&&n>=0)adjust(100*n/total);else updateInterstitialStatus();};
   exact.onkeydown=ev=>{if(ev.key==='Enter')exact.blur();};
  }
  refresh();
 }
 const note=el('small','Ideal geometric sites only. High or mixed site occupancies can create short interatomic distances; relax the decorated structure using your chosen potential.',host);note.className='interstitial-note';
}
function updateInterstitialStatus(){
 if(!I)return;
 for(const family of I.families){
  const status=$('interstitial-status-'+family);if(!status)continue;
  const total=model?.interstitialSites?.counts[family],data=model?.metadata.interstitials?.sublattices[family];
  if(total==null){status.textContent='Waiting for valid configuration.';for(const e of Object.keys(interstitials[family])){const exact=$('interstitial-exact-'+family+'-'+e);if(exact)exact.disabled=true;}continue;}
  const occupied=data?.occupied_count??0;
  status.textContent=total.toLocaleString()+' sites · '+occupied.toLocaleString()+' occupied · '+(100*occupied/total).toFixed(3)+'% realized';
  for(const e of Object.keys(interstitials[family])){const count=$('interstitial-count-'+family+'-'+e),n=data?.species_counts[e]??0;if(count)count.textContent=e+' atoms · '+(100*n/total).toFixed(3)+'% of sites · '+(100*n/model.metadata.count).toFixed(3)+' at.% of all atoms';
   const exact=$('interstitial-exact-'+family+'-'+e);if(exact){exact.disabled=false;exact.value=n;exact.max=Math.floor(total*Math.max(0,100-Object.entries(interstitials[family]).filter(([k])=>k!==e).reduce((a,[,v])=>a+v,0))/100+1e-8);}}
 }
}
function pickElement(symbol){
 if(I&&(interstitialPickMode||lightInterstitials.has(symbol))){interstitialFocus=symbol;chemistry();updateInterstitialStatus();return;}
 interstitialFocus=null;toggleHost(symbol);chemistry();schedule();
}
function chemistry(){
 updateReference();
 const parent=$('parent').value,proto=$('prototype').value,n=proto==='L21'?3:2;
 const firstRender=!chemistryTable;
 if(firstRender){
  const container=$('chem');
  el('p','Select alloy elements',container).className='chemistry-title';
  const hint=el('p','Phase colors describe pure elements. Other elements remain selectable for alloys.',container);
  hint.id='chemistry-phase-hint';hint.className='chemistry-phase-hint';
  chemistryTable=SFPeriodicTable.mount(container,{id:'crystal-periodic-elements',label:'Select alloy elements',describedBy:hint.id,onPick:pickElement,symbols:G.symbols});
  SFPeriodicTable.legend(container);
  phaseAlternatives=el('div','',container);phaseAlternatives.className='phase-alternatives';
  if(I){const choose=el('button','Choose any interstitial species',container);choose.type='button';choose.className='ptable-reset';choose.setAttribute('aria-pressed','false');choose.onclick=()=>{interstitialPickMode=!interstitialPickMode;choose.setAttribute('aria-pressed',String(interstitialPickMode));choose.textContent=interstitialPickMode?'Select an element in the periodic table':'Choose any interstitial species';chemistry();};interstitialPicker=el('div','',container);interstitialPicker.className='interstitial-picker';}
  chemistryControls=el('div','',container);
  if(I){interstitialControls=el('section','',container);interstitialControls.className='interstitial-panel';}
 }
 const chosen=Object.keys(composition);
 chemistryTable.refresh(symbol=>{
  const i=proto?ordered.indexOf(symbol):-1;
  const phase=PolyLabElements.option(parent,symbol);
  const light=!!I&&(interstitialPickMode||lightInterstitials.has(symbol)||I.families.some(f=>Object.hasOwn(interstitials[f],symbol))),interstitialSelected=light&&I.families.some(f=>Object.hasOwn(interstitials[f],symbol));
  return {selected:(proto?i>=0:Object.hasOwn(composition,symbol))||interstitialSelected,disabled:!!proto&&i<0&&ordered.length>=n&&!light,
    phase:phase?.kind,title:(phase?.note??'No pure-element '+parent+' reference.')+(light?' · Choose substitutional or interstitial sites.':''),color:i>=0?colors[i]:null};
 },{centerOn:firstRender?(proto?ordered[0]:chosen[0]):null});
 phaseAlternatives.replaceChildren();
 if(!proto&&chosen.length===1){
  const symbol=chosen[0];
  for(const alternative of PolyLabElements.availableLattices(symbol).filter(candidate=>candidate!==parent)){
   const button=el('button','Use '+symbol+' in '+alternative,phaseAlternatives);
   button.type='button';button.title=PolyLabElements.option(alternative,symbol).note;
   button.onclick=()=>{$('parent').value=alternative;parentChange();};
  }
 }
 renderInterstitialPicker();renderInterstitialControls();
 const host=chemistryControls;host.replaceChildren();
let resetRow=el('div','',host);resetRow.className='ptable-actions';let reset=el('button','Reset',resetRow);reset.className='ptable-reset';reset.type='button';reset.title='Clear all selected elements';reset.disabled=(proto?!ordered.length:!Object.keys(composition).length)&&!Object.values(interstitials).some(x=>Object.keys(x).length);reset.onclick=()=>{if(proto){ordered=[];}else{composition={};balanceElement=undefined;}interstitials={oct:{},tet:{}};interstitialFocus=null;chemistry();schedule();};
if(proto){let weights=proto==='L21'?[2,1,1]:['L12','D022','D03','D019'].includes(proto)?[3,1]:[1,1],sum=weights.reduce((a,b)=>a+b,0);weights.forEach((w,i)=>{let row=el('div',`Sublattice ${'ABC'[i]}: ${ordered[i]||'Select element'} · ${100*w/sum} at% (bulk)`,host);row.style.color=colors[i];});let swap=el('button',n===2?'Swap sublattices':'Rotate assignments',host);swap.disabled=ordered.length!==n;swap.onclick=()=>{ordered.push(ordered.shift());chemistry();schedule()};let label=el('label',`Degree of chemical order: ${order}%`,host);let slider=el('input','',host);slider.type='range';slider.min=0;slider.max=100;slider.step=1;slider.value=order;slider.oninput=()=>{order=+slider.value;label.textContent=`Degree of chemical order: ${order}%`;schedule()};el('small','0% random · 100% fully ordered',host);return;}let keys=Object.keys(composition);if(keys.length>=3){el('label','Composition adjustment',host);let mode=el('select','',host);mode.id='compositionMode';for(let [v,l] of [['balance','Balance element'],['proportional','Proportional'],['independent','Independent']])mode.add(new Option(l,v));mode.value=compositionMode;mode.onchange=()=>{compositionMode=mode.value;prepareComposition();chemistry();schedule()};if(compositionMode==='balance'){el('label','Balance element',host);let b=el('select','',host);b.id='balanceElement';keys.forEach(e=>b.add(new Option(e,e)));b.value=balanceElement;b.onchange=()=>{balanceElement=b.value;chemistry();schedule()};}}
let rows=el('div','',host),controls={};let total=el('div','',host);total.id='compositionTotal';function refresh(){for(let e of keys){let [slider,num]=controls[e];let locked=keys.length===1||(keys.length>=3&&compositionMode==='balance'&&e===balanceElement);let max=keys.length>=3&&compositionMode==='balance'&&!locked?100-keys.filter(k=>k!==e&&k!==balanceElement).reduce((a,k)=>a+composition[k],0):100;slider.max=num.max=Math.max(0,Math.round(max*100)/100);slider.disabled=num.disabled=locked;slider.value=num.value=composition[e];}let sum=Object.values(composition).reduce((a,b)=>a+b,0);total.textContent=(I?'Substitutional occupancy: ':'Total composition: ')+sum.toFixed(2)+(I?'% of host sites':' at%')+(Math.abs(sum-100)>.00001?' (must equal 100%)':'');total.style.color=Math.abs(sum-100)>.00001?'#b45309':'';}
for(let e of keys){let row=el('div','',rows);row.className='chemrow';el('span',e+(keys.length>=3&&compositionMode==='balance'&&e===balanceElement?'*':''),row);let slider=el('input','',row),num=el('input','',row);slider.type='range';num.type='number';for(let x of [slider,num]){x.min=0;x.max=100;x.step=.01;x.setAttribute('aria-label',e+(I?' percent of substitutional sites':' atomic percent'));}controls[e]=[slider,num];slider.oninput=()=>{adjustComposition(e,+slider.value);refresh();schedule()};num.onchange=()=>{if(num.value!==''&&Number.isFinite(+num.value))adjustComposition(e,+num.value);refresh();schedule()};num.onkeydown=ev=>{if(ev.key==='Enter')num.blur()};}
let eq=el('button','Equiatomic',host);eq.onclick=()=>{allocate(keys,100,keys.map(()=>1));refresh();schedule()};let norm=el('button','Normalize composition',host);norm.onclick=()=>{normalizeComposition();refresh();schedule()};refresh();}
let compositionMode='balance',balanceElement='Ni';
function allocate(keys,total,weights){if(!keys.length)return;let units=Math.round(total*100),sum=weights.reduce((a,b)=>a+b,0);let raw=weights.map(w=>units*(sum?w/sum:1/keys.length)),counts=raw.map(Math.floor),left=units-counts.reduce((a,b)=>a+b,0);let rank=raw.map((v,i)=>i).sort((a,b)=>(raw[b]-counts[b])-(raw[a]-counts[a])||a-b);for(let i=0;i<left;i++)counts[rank[i]]++;keys.forEach((e,i)=>composition[e]=counts[i]/100);}
function normalizeComposition(){let keys=Object.keys(composition);allocate(keys,100,keys.map(e=>composition[e]));}
function prepareComposition(){let keys=Object.keys(composition);if(!keys.includes(balanceElement))balanceElement=keys.slice().sort((a,b)=>composition[b]-composition[a])[0];if(keys.length<=2||compositionMode!=='independent')normalizeComposition();}
function adjustComposition(e,v){let keys=Object.keys(composition),others=keys.filter(k=>k!==e);v=Math.round(Math.max(0,Math.min(100,v))*100)/100;if(keys.length===1){composition[e]=100;return;}if(keys.length===2){composition[e]=v;composition[others[0]]=Math.round((100-v)*100)/100;return;}if(compositionMode==='independent'){composition[e]=v;return;}if(compositionMode==='balance'){if(e===balanceElement)return;let fixed=others.filter(k=>k!==balanceElement).reduce((a,k)=>a+composition[k],0);composition[e]=Math.min(v,Math.round((100-fixed)*100)/100);composition[balanceElement]=Math.round((100-fixed-composition[e])*100)/100;return;}composition[e]=v;allocate(others,100-v,others.map(k=>composition[k]));}

function parentChange(){let p=$('parent').value;$('prototype').replaceChildren(new Option('Random substitutional',''));G.prototypes[p].forEach(x=>$('prototype').add(new Option(x,x)));chemistry();schedule();}function settings(){return {...Object.fromEntries(['parent','prototype','plane'].filter(k=>$(k)).map(k=>[k,$(k).value])),mode:slabLab?'slab':'bulk',reservoirSpecies:slabLab?$('reservoirSpecies')?.value||'':'',...Object.fromEntries(['a','ratio','nx','ny','nz','layers','frozen','vacuum','seed'].filter(k=>$(k)).map(k=>[k,+$(k).value])),nz:slabLab?1:+$('nz').value,composition:{...composition},hostElement:$('prototype').value?ordered[0]:Object.keys(composition)[0],species:[...ordered],order:order/100,...(I?{interstitials:structuredClone(interstitials)}:{})}}function updateSurfaceOptions(){
 if(!slabLab)return;
 const parent=$('parent').value,proto=$('prototype').value,plane=$('plane'),previous=plane.value;
 const options=[...G.surfaces[parent]];
 if(['L10','D022'].includes(proto))options.push({id:'001',label:'(001) · Tetragonal axis'});
 const key=options.map(v=>v.id).join('|');
 if(plane.dataset.options!==key){
  plane.replaceChildren(...options.map(v=>new Option(v.label,v.id)));
  plane.dataset.options=key;
  if(options.some(v=>v.id===previous))plane.value=previous;
 }
 $('surfaceNote').textContent=proto?'Indices refer to the parent lattice; ordered slabs may require larger in-plane repeats.':'Low-index planes; z is the surface normal.';
}
let siteCatalog=null,siteSide='upper',siteVisible=true,siteFamilies=new Set();
function invalidateSites(message='Slab changed. Find adsorption sites for this configuration.'){
 if(!slabLab)return;
 siteCatalog=null;siteFamilies.clear();$('siteResults').hidden=true;$('siteStatus').textContent=message;$('siteStatus').classList.remove('error');
 $('downloadSites').disabled=true;$('generateSites').disabled=!model;
}
function schedule(){
 clearTimeout(timer);model=null;invalidateSites('Updating slab…');
 $('ratioWrap').hidden=!($('parent').value==='HCP'||['L10','D022'].includes($('prototype').value));
 $('ratioLabel').textContent=$('prototype').value==='D022'?'Axial ratio (c/2a)':'Axial ratio (c/a)';
 updateSurfaceOptions();
 if(slabLab){
  $('frozen').max=+$('layers').value-1;$('frozen').value=Math.min(+$('frozen').value,+$('frozen').max);
  $('layerLabel').textContent=$('layers').value+' planes';$('freezeLabel').textContent=$('frozen').value+' planes';
 }
 $('bc').textContent=slabLab?'Periodic x/y; nonperiodic z.':'Periodic x/y/z.';
 for(let k of ['data','meta','next','crystallab-diffusion','generateSites'])if($(k))$(k).disabled=true;
 $('stats').textContent='Updating configuration…';updateInterstitialStatus();draw();timer=setTimeout(build,180);
}
function build(){
 try{
  const c=settings();model=G.generate(c);const m=model.metadata;
  if(slabLab){
   m.laboratory='slabLab';const raw=model.data;model.data=()=>raw().replace(/^CrystalLab /,'slabLab ');
   $('layerLabel').textContent=c.layers+' planes · '+m.atomic_span.toFixed(2)+' Å atomic span';
  }
  $('stats').textContent=`${m.count.toLocaleString()} atoms
Box (Å): ${model.dims.map(v=>v.toFixed(2)).join(' × ')}
Frozen atoms: ${m.frozen_atom_ids.length}
Realized composition: ${Object.entries(m.composition).map(([e,n])=>e+' '+(100*n/m.count).toFixed(3)+' at%').join(' · ')}`;
  if(m.interstitials)$('stats').textContent+=`
Host lattice: ${m.interstitials.host_atom_count.toLocaleString()} atoms · Interstitials: ${(m.count-m.interstitials.host_atom_count).toLocaleString()} atoms`;
  updateInterstitialStatus();
  if(slabLab)$('stats').textContent+=`
Surface: ${$('plane').selectedOptions[0].textContent}
Atomic slab span: ${m.atomic_span.toFixed(2)} Å`;
  if(c.prototype)$('stats').textContent+=`
Requested order: ${(100*m.requested_order).toFixed(1)}% · Realized: ${(100*m.realized_order).toFixed(2)}%`;
  $('legend').replaceChildren();model.elements.forEach((e,i)=>{let x=el('span',e+'  ',$('legend'));x.style.color=colors[i%colors.length];x.style.fontWeight='bold'});
  for(let k of ['data','meta','next','crystallab-diffusion','generateSites'])if($(k))$(k).disabled=false;
  if(slabLab)invalidateSites('Find candidate sites on the generated slab.');
 }catch(e){model=null;updateInterstitialStatus();$('stats').textContent=e.message;$('legend').replaceChildren();invalidateSites('Generate a valid slab first.')}
 draw();
}
function siteStatus(message,error=false){$('siteStatus').textContent=message;$('siteStatus').classList.toggle('error',error);}
function updateSiteVisibility(){
 $('showSites').setAttribute('aria-pressed',String(siteVisible));$('hideSites').setAttribute('aria-pressed',String(!siteVisible));draw();
}
function renderSiteFilters(){
 const host=$('siteFilters');host.replaceChildren();
 const counts=new Map();
 for(const site of siteCatalog.sites)counts.set(site.kind,(counts.get(site.kind)||0)+1);
 for(const [kind,label] of Object.entries(SFAdsorption.labels)){
  if(!counts.has(kind))continue;
  const b=el('button','',host);b.type='button';b.setAttribute('aria-pressed','true');
  const dot=el('span','',b);dot.className='site-dot';dot.style.background=SFAdsorption.colors[kind];
  el('span',label+' · '+counts.get(kind).toLocaleString(),b);
  b.onclick=()=>{if(siteFamilies.has(kind))siteFamilies.delete(kind);else siteFamilies.add(kind);b.setAttribute('aria-pressed',String(siteFamilies.has(kind)));draw();};
 }
}
async function selectedAdsorptionCatalog(current,catalog){
 if(!catalog)return null;
 const sites=catalog.sites.filter(s=>siteFamilies.has(s.kind));
 if(!sites.length||sites.length>24000)throw Error('Select 1–24,000 adsorption sites for GC-MC; adjust site families or reduce slab repeats.');
 if(!crypto.subtle)throw Error('Open simsForge over HTTPS or localhost to fingerprint the host.');
 const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(current.data()))),v=>v.toString(16).padStart(2,'0')).join('');
 return {...catalog,sites,faces:catalog.faces.map(f=>({...f,site_count:sites.filter(s=>s.side===f.side).length})).filter(f=>f.site_count>0),search:{...catalog.search,selected_families:[...siteFamilies]},host_data_sha256:hash,host_data_filename:'structure.data',units:'angstrom'};
}
function initializeAdsorption(){
 if(!slabLab)return;
 const reservoir=$('reservoirSpecies');
 if(reservoir){for(const symbol of G.symbols)reservoir.add(new Option(symbol,symbol));reservoir.onchange=schedule;}
 const clear=()=>{invalidateSites('Search settings changed. Find sites again.');draw();};
 $('siteSides').querySelectorAll('button').forEach(b=>b.onclick=()=>{
  siteSide=b.dataset.side;$('siteSides').querySelectorAll('button').forEach(x=>x.setAttribute('aria-pressed',String(x===b)));clear();
 });
 $('siteHeightSlider').oninput=()=>{$('siteHeight').value=$('siteHeightSlider').value;clear();};
 $('siteHeight').oninput=()=>{$('siteHeightSlider').value=$('siteHeight').value;clear();};
 $('generateSites').onclick=()=>{
  if(!model)return;
  invalidateSites();try{
   siteCatalog=SFAdsorption.scan(model,{repeats:[+$('nx').value,+$('ny').value],height_A:+$('siteHeight').value,surface:siteSide});
   siteFamilies=new Set(siteCatalog.sites.map(s=>s.kind));siteVisible=true;renderSiteFilters();$('siteResults').hidden=false;$('downloadSites').disabled=false;
   const faces=siteCatalog.faces.map(f=>(f.side==='upper'?'Upper':'Lower')+': '+f.site_count.toLocaleString()+(f.frozen?' (frozen face)':'')).join(' · ');
   siteStatus(siteCatalog.sites.length.toLocaleString()+' candidates · '+faces+(siteCatalog.sites.length>16000?' · Preview sampled for performance.':''));
   updateSiteVisibility();
  }catch(e){siteStatus(e.message,true);draw();}
 };
 $('showSites').onclick=()=>{siteVisible=true;updateSiteVisibility();};
 $('hideSites').onclick=()=>{siteVisible=false;updateSiteVisibility();};
 $('downloadSites').onclick=async()=>{
  if(!siteCatalog||!model)return;const catalog=siteCatalog,current=model;$('downloadSites').disabled=true;
  try{
   const selected=await selectedAdsorptionCatalog(current,catalog);
   if(catalog!==siteCatalog||current!==model)return;
   save(JSON.stringify(selected,null,2)+'\n','slablab-adsorption-sites.json');
  }catch(e){siteStatus(e.message,true);}
  finally{if(siteCatalog)$('downloadSites').disabled=false;}
 };
 $('topView').onclick=()=>{yaw=0;pitch=Math.PI/2;zoom=1;draw();};
 $('bottomView').onclick=()=>{yaw=0;pitch=-Math.PI/2;zoom=1;draw();};
}
function draw(){
 let canvas=$('view'),dp=devicePixelRatio,w=canvas.width=canvas.clientWidth*dp,h=canvas.height=canvas.clientHeight*dp,ctx=canvas.getContext('2d');if(!model)return;
 // Fit the projected slab box, rather than its 3D diagonal, so the vacuum
 // and thickness do not shrink a top-down surface view.
 const [dx,dy,dz]=model.dims;
 const spanX=Math.abs(Math.cos(yaw))*dx+Math.abs(Math.sin(yaw))*dy;
 const spanY=Math.abs(Math.sin(pitch)*Math.sin(yaw))*dx+Math.abs(Math.sin(pitch)*Math.cos(yaw))*dy+Math.abs(Math.cos(pitch))*dz;
 let scale=.83*(slabLab?Math.min(w/spanX,h/spanY):Math.min(w,h)/Math.hypot(...model.dims))*zoom,pts=[],stride=Math.max(1,Math.ceil(model.atoms.length/12000));
 function project(p){let [a,b,z]=p.map((v,j)=>v-model.dims[j]/2),x=a*Math.cos(yaw)-b*Math.sin(yaw),y=a*Math.sin(yaw)+b*Math.cos(yaw);return [w/2+x*scale,h/2+(y*Math.sin(pitch)-z*Math.cos(pitch))*scale,y*Math.cos(pitch)+z*Math.sin(pitch)];}
 for(let i=0;i<model.atoms.length;i+=stride){let atom=model.atoms[i];pts.push([...project(atom.p),atom,false]);}
 if(I&&model.interstitialSites&&showInterstitialSites.size){
  const occupied=new Set(model.atoms.filter(a=>a.interstitial).map(a=>a.interstitial+':'+a.siteIndex));
  for(const f of showInterstitialSites){
   const n=model.interstitialSites.counts[f],step=Math.max(1,Math.ceil(n/4000));
   for(let i=0;i<n;i+=step)if(!occupied.has(f+':'+i))pts.push([...project(model.interstitialSites.position(f,i)),{kind:f,crystalSite:true},true]);
  }
 }
 if(slabLab&&siteCatalog&&siteVisible){
  const visible=siteCatalog.sites.filter(s=>siteFamilies.has(s.kind)),step=Math.max(1,Math.ceil(visible.length/16000));
  for(let i=0;i<visible.length;i+=step)pts.push([...project(visible[i].position_A),visible[i],true]);
 }
 pts.sort((a,b)=>a[2]-b[2]);let r=Math.max(.65*dp,Math.min(12*dp,model.metadata.lattice_parameter*scale*+$('radius').value));
 for(let [x,y,z,a,site] of pts){
  ctx.globalAlpha=site?1:.65+.35*(z/Math.hypot(...model.dims)+.5);ctx.fillStyle=site?(a.crystalSite?(a.kind==='oct'?'#76B8CF':'#E1AA72'):SFAdsorption.colors[a.kind]):a.fixed?'#9aa2aa':colors[model.elements.indexOf(a.element)%colors.length];
  ctx.beginPath();ctx.arc(x,y,site?Math.max(1.35*dp,r*.48):a.interstitial?Math.max(1.35*dp,r*.7):r,0,Math.PI*2);ctx.fill();
  ctx.strokeStyle=site?'#f2f4f7':'#142333';ctx.lineWidth=(site ? .8 : .45)*dp;ctx.stroke();
 }
 ctx.globalAlpha=1;ctx.strokeStyle='#b6c9dc88';
 for(let i=0;i<8;i++)for(let j=0;j<3;j++)if(!(i&(1<<j))){let a=project(model.dims.map((v,k)=>i&(1<<k)?v:0)),b=project(model.dims.map((v,k)=>(i|(1<<j))&(1<<k)?v:0));ctx.beginPath();ctx.moveTo(...a.slice(0,2));ctx.lineTo(...b.slice(0,2));ctx.stroke();}
}
$('view').onpointerdown=e=>{drag=[e.clientX,e.clientY];$('view').setPointerCapture(e.pointerId)};
$('view').onpointermove=e=>{if(drag){yaw-=(e.clientX-drag[0])*.01;pitch+=(e.clientY-drag[1])*.01;drag=[e.clientX,e.clientY];draw()}};
$('view').onpointerup=$('view').onpointercancel=()=>drag=null;
$('view').addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.25,Math.min(8,zoom*Math.exp(-e.deltaY*.001)));draw()},{passive:false});
$('resetView').onclick=()=>{yaw=.35;pitch=.25;zoom=1;draw()};$('radius').oninput=draw;
function save(text,name){let u=URL.createObjectURL(new Blob([text])),a=document.createElement('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)}
$('data').onclick=()=>{if(model)save(model.data(),'structure.data')};
$('meta').onclick=()=>{if(model)save(JSON.stringify(model.metadata,null,2),'defectlab.json')};
$('next').onclick=async()=>{
 try{
  if(!model)throw Error('Generate a configuration first.');
  if(SF.guided&&model.metadata.geometry!=='bulk')throw Error('Quick Start requires a periodic bulk crystal from crystalLab.');
  // A new slab cannot inherit a GB-specific site manifest or its design draft.
  const p={schema_version:1,id:crypto.randomUUID(),data:new File([model.data()],'structure.data',{type:'text/plain'}),metadata:model.metadata};
  if(slabLab){const current=model,catalog=siteCatalog;const selected=await selectedAdsorptionCatalog(current,catalog);if(current!==model||catalog!==siteCatalog)throw Error('Slab changed; regenerate and transfer again.');const name=selected?'slablab-adsorption-sites.json':'';const old=await DLStore.get();Object.assign(p,{mcSiteManifest:selected,mcSiteManifestName:name,...(old?.draftDesign?{draftDesign:{...old.draftDesign,mcSiteManifest:selected,mcSiteManifestName:name}}:{})});}
  if(!slabLab){const old=await DLStore.get();Object.assign(p,{mcSiteManifest:null,mcSiteManifestName:'',...(old?.draftDesign?{draftDesign:{...old.draftDesign,mcSiteManifest:null,mcSiteManifestName:''}}:{})});}
  await SFProjectChemistry.checkData(p.data,p.metadata);await SF.transfer(p);location.href=SF.href('simulation');
 }catch(e){alert(e.message)}
};
$('restoreLattice').onclick=()=>{updateReference(true);schedule()};
$('parent').onchange=parentChange;
$('prototype').onchange=()=>{ordered=[];order=100;if(['L10','D022'].includes($('prototype').value))$('ratio').value=1;chemistry();schedule()};
for(let k of ['plane','a','ratio','nx','ny','nz','layers','frozen','vacuum','seed'])if($(k))$(k).oninput=schedule;
window.addEventListener('resize',draw);initializeAdsorption();parentChange();
if(slabLab&&SF.guided)location.replace(SF.href('standard'));
// Preserve existing slab drafts when migrating from the former combined builder.
const former=SF.read('standard'),wasSlab=former?.fields?.some(f=>f.id==='mode'&&f.value==='slab');
if(!SF.guided&&wasSlab&&!SF.read('slablab'))SF.write('slablab',former);
const draft=SF.read(labKey);
if(draft){$('parent').value=draft.parent;parentChange();$('prototype').value=draft.prototype;composition=draft.composition;ordered=draft.ordered;order=draft.order;interstitials=I?{oct:{...draft.interstitials?.oct},tet:{...draft.interstitials?.tet}}:{oct:{},tet:{}};compositionMode=draft.mode;balanceElement=draft.balance;chemistry();updateSurfaceOptions();for(const f of draft.fields??[]){if(!f.id||f.id==='mode')continue;const input=$(f.id);if(input){input.value=f.value;if(['checkbox','radio'].includes(input.type))input.checked=f.checked;}}schedule();}
if(!draft&&SFProjectChemistry.context()){
 const h=SFProjectChemistry.initialHost(SFProjectChemistry.context().plan.elements,PolyLabElements,$('parent').value);
 if(h){$('parent').value=h.parent;composition={[h.element]:100};balanceElement=h.element;parentChange();}
}
SFProjectChemistry.mountLab({apply(recipe){
 if($('prototype').value)throw Error('Select Random substitutional before applying a composition preset.');
 if(recipe.composition[$('reservoirSpecies')?.value])throw Error('Remove the corresponding reserved insertion species before applying this host preset.');
 composition={...recipe.composition};balanceElement=recipe.host;compositionMode='balance';chemistry();schedule();SF.pending();
}});
const draftValue=()=>({parent:$('parent').value,prototype:$('prototype').value,composition,ordered,order,...(I?{interstitials}:{}),mode:compositionMode,balance:balanceElement,fields:SF.fields().filter(f=>!['siteHeight','siteHeightSlider'].includes(f.id)&&!f.id.startsWith('interstitial-exact-'))});
let lastDraft=JSON.stringify(draftValue());if(!draft){SF.write(labKey,draftValue());SF.pending();}
if(!SF.guided)DLStore.get().then(active=>{if(active?.metadata?.geometry&&active.metadata.geometry!==(slabLab?'slab':'bulk')&&SF.read('lab')===labKey)SF.pending();}).catch(()=>{});
SF.setup(()=>{let d=draftValue(),j=JSON.stringify(d);if(j!==lastDraft){SF.write(labKey,d);SF.pending();lastDraft=j;}});
if(SF.guided&&!slabLab){
 const note=document.createElement('p');note.textContent=SF.quickStart?'Quick Start · Build a fully periodic bulk crystal, then continue to the Simulation Designer.':'This Quick Start project is unavailable. Return to Quick Start to create or reopen a project.';
 document.querySelector('main').prepend(note);
}
if(!SF.guided&&!slabLab){
 const b=document.createElement('button');b.type='button';b.id='crystallab-diffusion';b.textContent='Explore in diffusionLab';b.disabled=$('next').disabled||!model;$('next').after(b);
 b.onclick=async()=>{try{
  if(!model)throw Error('Generate a crystal before opening diffusionLab.');
  await SFProjectChemistry.checkData(new File([model.data()],'structure.data'),model.metadata);
  await DLStore.putDiffusion({data:new File([model.data()],'structure.data',{type:'text/plain'}),metadata:model.metadata,configuration_origin:'crystalLab configuration'});
  location.href=SF.href('diffusion')+(SFStage.valid?'&':'?')+'handoff=1';
 }catch(e){alert(e.message);}};
}
