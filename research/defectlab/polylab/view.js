/* polyLab projection and user controls. Coordinates come from the generator, not a schematic. */
(() => {
'use strict';
const $=id=>document.getElementById(id), engine=window.PolyLab, custom=window.PolyLabCustom, exporter=window.PolyLabExport, frames=window.PolyLabFrame, starter=window.PolyLabStarter, materials=window.PolyLabElements;
const status=$('status'), form=$('cell-form'), canvas=$('preview');
const cardList=$('catalog'), el=$('element'), note=$('description'), panel=$('details'), seed=$('seed');
const outputButtons=[...document.querySelectorAll('[data-export],#continue')];
const viewButtons=[...document.querySelectorAll('[data-view]')];
const parentButtons=[...document.querySelectorAll('[data-parent]')];
const modeButtons=[...document.querySelectorAll('[data-mode]')];
const orientationKeys=['axisPolarDeg','axisAzimuthDeg','angleDeg','normalPolarDeg','normalAzimuthDeg'];
const customSizeKeys=['lx','ly','lz','overlapFraction'];
const customKeys=[...orientationKeys,...customSizeKeys];
const presetSizeKeys=['nx','ny','nz'];
const parents={FCC:'Face-centered cubic (FCC)',BCC:'Body-centered cubic (BCC)',HCP:'Hexagonal close-packed (HCP)'};
const defaultSymbols=materials.defaults, allowCustom=$('allow-custom-element');
const axial=$('c-over-a');
const mgBenchmarks={
  'hcp-sigma7-1230':{value:'253.91',reported:'254, Liu EAM',url:'https://doi.org/10.1016/j.commatsci.2024.113025'},
  'hcp-sigma13-0001':{value:'144.82',reported:'150, DFT (different method)',url:'https://doi.org/10.1039/D1TA02419A'},
  'hcp-sigma13-2570':{value:'287.94',reported:'280.8, Liu EAM (single interface)',url:'https://www.academia.edu/117702994/Coupling_Molecular_Dynamics_and_Machine_Learning_for_Predicting_Aluminum_Segregation_to_Magnesium_Grain_Boundaries'},
};
const drafts=new Map();
let activeParent, mode='catalog';
const inCustom=()=>mode==='custom';
const draftKey=(parent=activeParent)=>mode+':'+parent;
const family=w=>w.parent??'FCC';
const views={iso:[.35,.25],xz:[0,0],yz:[-Math.PI/2,0],xy:[0,-Math.PI/2]};
const colors=['#426f9a','#ab6038'];
const maxPreviewAtoms=6000;
const defaultView='xy';
let preset, model, builtElement, builtA, fitView=defaultView, view=defaultView, angles=views[defaultView].slice(), zoom=1, frame, previewAtoms=[], pointer, changed=false;
let latestStage=0;
let siteResult=null, siteSnapshot=null, siteWorker=null, siteEpoch=0;
const interstitial=window.PolyLabInterstitial;
const ignoresPbcGb=()=>!!interstitial?.supportsIgnorePbcGb(model)&&$('site-ignore-pbc-gb').checked;
function refreshSiteScope(){
  const supported=!!interstitial?.supportsIgnorePbcGb(model)&&!changed;
  $('site-ignore-pbc-gb').disabled=!supported;
  $('site-bulk').disabled=supported&&ignoresPbcGb();
  $('site-scope-help').textContent=supported
    ?ignoresPbcGb()?'Only central grain boundary candidates and routes. Seam and grain-interior candidates are excluded; periodic boundaries stay on.'
      :'Limit voids and diffusion paths to the central grain boundary. The cell stays periodic.'
    :'Available on periodic two-boundary bicrystals. A nonperiodic custom cell already has only one interface.';
}
const sourceAtoms=source=>source.atoms.length<=maxPreviewAtoms?source.atoms:source.atoms.filter((_,i)=>Math.floor((i+1)*maxPreviewAtoms/source.atoms.length)!==Math.floor(i*maxPreviewAtoms/source.atoms.length));
const say=message=>{status.hidden=!message;status.textContent=message||'';};
if(!engine||!frames||!Array.isArray(engine.catalog)||!engine.catalog.length){say('The bicrystal generator is unavailable. Reload this page to try again.');return;}
const E=(tag,text)=>{const node=document.createElement(tag);if(text!=null)node.textContent=text;return node;};
const asText=x=>Array.isArray(x)?x.join(' '):String(x??'');
const setNumber=(key,value)=>{form.elements.namedItem(key).value=value;};
const setOutputs=ok=>{for(const button of outputButtons)button.disabled=!ok||!exporter;};
const markDraft=()=>{
  if(window.SFStage?.workspace)localStorage.setItem(SFStage.draftKey()+':pendingGeometry','true');
  if(!model||changed)return;
  changed=true;setOutputs(false);clearSiteResult(true);
  say('Settings changed. Update the preview before exporting.');
};
function settings(){
  const a=form.elements.a.valueAsNumber;
  const option = name => form.elements.namedItem(name).valueAsNumber;
  const keys=inCustom()?customKeys:presetSizeKeys;
  const config={a,...Object.fromEntries(keys.map(k=>[k,option(k)]))};
  if(inCustom())config.parent=activeParent;
  else{
    config.presetId=preset.id;
    if(preset.id==='bcc-sigma3-112'&&seed.value==='mirror')config.shiftXFraction=0;
  }
  if(activeParent==='HCP')config.cOverA=axial.valueAsNumber;
  return config;
}
const parentDefaults=()=>frames.presetDefaults(activeParent);
const referenceDefaults=(id,element=el.value)=>!inCustom()&&starter?.defaults(id,element,seed.value);
const selectedMaterial=()=>materials.option(activeParent,el.value,allowCustom.checked);
const defaultA=()=>selectedMaterial()?.a??'';
const defaultAxial=()=>selectedMaterial()?.cOverA??Math.sqrt(8/3);
function setDimensions(){
  const reference=referenceDefaults(preset?.id??parentDefaults().presetId);
  const d=inCustom()?frames.customDefaults(activeParent):(reference??parentDefaults());
  for(const key of inCustom()?customKeys:presetSizeKeys)setNumber(key,d[key]);
  setNumber('a',reference?.a??defaultA());
  if(activeParent==='HCP')setNumber('cOverA',reference?.cOverA??defaultAxial());
}
function saveDraft(){
  if(activeParent)drafts.set(draftKey(),{values:settings(),symbol:el.value,seed:seed.value,valid:form.checkValidity(),chemistry:JSON.parse(JSON.stringify(chemistry)),chemSeed:$('chem-seed').value});
}
function setMode(next){
  if(next===mode)return;
  if(next==='custom'&&!custom){say('The custom grain boundary generator is unavailable. Reload to try again.');return;}
  const parent=activeParent;
  saveDraft();
  mode=next;$('geometry-mode').value=next;
  activeParent=undefined;
  for(const b of modeButtons)b.setAttribute('aria-pressed',String(b.dataset.mode===next));
  $('catalog-title').textContent=inCustom()?'Parent crystal':'Boundary catalog';
  $('reset-cell').textContent=inCustom()?'Reset custom inputs':'Reset cell';
  $('catalog').hidden=inCustom();
  $('custom-controls').hidden=!inCustom();
  $('custom-caveat').hidden=!inCustom();
  $('preset-caveat').hidden=inCustom();
  $('periodic-legend').hidden=inCustom();
  $('grain-a-label').textContent=inCustom()?'Grain A':'Grain 1';
  $('grain-b-label').textContent=inCustom()?'Grain B':'Grain 2';
  for(const label of document.querySelectorAll('.preset-size,.custom-size'))label.hidden=label.classList.contains('preset-size')?inCustom():!inCustom();
  for(const name of [...customKeys,...presetSizeKeys]){
    const input=form.elements.namedItem(name);
    const enabled=customKeys.includes(name)===inCustom();
    input.disabled=!enabled;input.required=enabled;
  }
  setParent(parent);
}
const symbolsByNumber=materials.symbolsByNumber;
let chemistry={alloy:{},interstitial:[]};
function renderChem(){
 const list=$('chem-list');list.replaceChildren();
 const controls=new Map(), total=E('p');
 const sum=()=>Object.values(chemistry.alloy).reduce((a,b)=>a+b,0);
 const refresh=()=>{for(const [symbol,[slider,num]] of controls){const max=symbol===el.value?100:Math.max(0,Math.round((100-sum()+chemistry.alloy[symbol])*100)/100);slider.max=num.max=max;slider.value=num.value=symbol===el.value?Math.max(0,100-sum()).toFixed(2):chemistry.alloy[symbol];}total.textContent='Substitutional occupancy: '+(100-sum()+sum()).toFixed(2)+'% · '+el.value+' balances the host sites';};
 for(const symbol of [el.value,...Object.keys(chemistry.alloy)]){
  const row=E('div');row.className='chemrow';const slider=E('input'),num=E('input');slider.type='range';num.type='number';
  for(const input of [slider,num]){input.min=0;input.max=100;input.step=.01;input.disabled=symbol===el.value;input.setAttribute('aria-label',symbol+' substitutional at.%');}
  const adjust=value=>{if(!Number.isFinite(value))return;chemistry.alloy[symbol]=Math.round(Math.max(0,Math.min(Number(slider.max),value))*100)/100;refresh();queueBuild();};
  slider.oninput=()=>adjust(slider.valueAsNumber);num.onchange=()=>{adjust(num.valueAsNumber);refresh();};
  controls.set(symbol,[slider,num]);row.append(E('span',symbol+(symbol===el.value?'*':'')),slider,num);list.append(row);
 }
 const actions=E('div');actions.className='chem-actions';for(const [label,fn] of [['Reset alloy',()=>{chemistry.alloy={};}],['Equiatomic',()=>{const keys=Object.keys(chemistry.alloy);for(const key of keys)chemistry.alloy[key]=Math.floor(10000/(keys.length+1))/100;}]]){const b=E('button',label);b.type='button';b.className='secondary';b.onclick=()=>{fn();renderChem();refreshElementTable();build();};actions.append(b);}list.append(total,actions);refresh();
 const quick=$('interstitial-picker');quick.replaceChildren();for(const symbol of [...new Set(['H','He','B','C','N','O',...chemistry.interstitial])]){const b=E('button',symbol);b.type='button';b.className='secondary';b.disabled=symbol===el.value||Object.hasOwn(chemistry.alloy,symbol);b.setAttribute('aria-pressed',String(chemistry.interstitial.includes(symbol)));b.onclick=()=>pickInterstitial(symbol);quick.append(b);}
}
function pickHost(symbol){
 if(symbol===el.value)return;delete chemistry.alloy[symbol];chemistry.interstitial=chemistry.interstitial.filter(s=>s!==symbol);el.value=symbol;renderChem();el.onchange();
}
function pickAlloy(symbol){
 if(symbol===el.value)return;
 if(Object.hasOwn(chemistry.alloy,symbol))delete chemistry.alloy[symbol];else{chemistry.alloy[symbol]=Math.max(0,Math.min(10,100-Object.values(chemistry.alloy).reduce((a,b)=>a+b,0)));chemistry.interstitial=chemistry.interstitial.filter(s=>s!==symbol);}
 renderChem();refreshElementTable();build();
}
function pickInterstitial(symbol){
 if(symbol===el.value||Object.hasOwn(chemistry.alloy,symbol))return;
 if(chemistry.interstitial.includes(symbol))chemistry.interstitial=chemistry.interstitial.filter(s=>s!==symbol);else chemistry.interstitial.push(symbol);
 renderChem();refreshElementTable();build();
}
$('chem-seed').onchange=()=>build();
const picker=SFPeriodicTable.mount($('element-table'),{id:'periodic-elements',label:'Select parent element',describedBy:'element-hint',onPick:pickHost});
SFPeriodicTable.legend($('element-table'));
const alloyPicker=SFPeriodicTable.mount($('alloy-table'),{id:'alloy-elements',label:'Select substitutional elements',onPick:pickAlloy});
SFPeriodicTable.legend($('alloy-table'));
const interstitialPicker=SFPeriodicTable.mount($('interstitial-table'),{id:'interstitial-elements',label:'Select empty interstitial species',onPick:pickInterstitial});
function setElementOptions(parent,value){
  const symbols=allowCustom.checked?symbolsByNumber:Object.keys(materials.forParent(parent));
  el.replaceChildren(...symbols.map(symbol=>new Option(symbol,symbol)));
  el.value=symbols.includes(value)?value:defaultSymbols[parent];
}
function refreshElementTable(center=false){
  picker.refresh(symbol=>{
    const info=materials.option(activeParent,symbol,allowCustom.checked);
    return {selected:symbol===el.value,disabled:!info,phase:info?.kind,
      title:info?.note??'Not a listed '+activeParent+' phase. Enable custom prototypes to use this element.'};
  },{centerOn:center?el.value:null});
  alloyPicker.refresh(symbol=>({selected:Object.hasOwn(chemistry.alloy,symbol),disabled:symbol===el.value,phase:materials.option(activeParent,symbol)?.kind}));
  interstitialPicker.refresh(symbol=>({selected:chemistry.interstitial.includes(symbol),disabled:symbol===el.value||Object.hasOwn(chemistry.alloy,symbol)}));
  seed.options[0].textContent=el.value==='Fe'?'Fe reference starter (shifted)':'Shifted interface';
  seed.options[1].textContent=el.value==='Fe'?'Fe mirror starter (unshifted)':'Mirror interface (unshifted)';
  const info=selectedMaterial();
  const families=materials.availableLattices(el.value);
  $('element-hint').textContent=el.value+' · '+activeParent+' — '+info.note+
    (families.length>1?' Listed prototypes: '+families.join(', ')+'.':'');
  const links=$('alternate-lattices');
  links.replaceChildren();
  for(const parent of families.filter(p=>p!==activeParent)){
    const symbol=el.value, button=E('button','Use '+symbol+' in '+parent);
    button.type='button';button.className='secondary';
    button.onclick=()=>setParent(parent,symbol);
    links.append(button);
  }
}
function setParent(parent,requestedElement=null){
  if(parent===activeParent)return;
  const entries=engine.catalog.filter(item=>family(item)===parent);
  if(!entries.length){say('No '+parent+' boundaries are available.');return;}
  const previous=activeParent?el.value:null;
  saveDraft();
  activeParent=parent;
  const hcp=parent==='HCP';
  $('axial-field').hidden=!hcp;
  axial.disabled=!hcp;
  axial.required=hcp;
  $('a-label').textContent=hcp?'Basal lattice parameter, a (Å)':'Lattice parameter (Å)';
  for(const b of parentButtons)b.setAttribute('aria-pressed',String(b.dataset.parent===parent));
  const draft=drafts.get(draftKey(parent));
  const carry=materials.option(parent,previous)?previous:null;
  setElementOptions(parent,requestedElement??draft?.symbol??carry);
  const restore=!!draft?.valid&&el.value===draft.symbol;
  seed.value=restore?draft.seed:'benchmark';chemistry=restore&&draft.chemistry?JSON.parse(JSON.stringify(draft.chemistry)):{alloy:{},interstitial:[]};$('chem-seed').value=restore?draft.chemSeed??42:42;renderChem();
  refreshElementTable(true);
  if(restore){
    for(const key of [...(inCustom()?customKeys:presetSizeKeys),'a',...(hcp?['cOverA']:[])])setNumber(key,draft.values[key]);
  }else setDimensions();
  cardList.replaceChildren();
  if(inCustom()){
    preset={id:'custom-'+parent,title:'Custom '+parent+' bicrystal'};
    $('seed-field').hidden=true;
    build();
    return;
  }
  cardList.setAttribute('aria-label','Select a '+parent+' CSL boundary');
  for(const item of entries){
    const button=E('button');button.type='button';button.className='preset';button.dataset.preset=item.id;button.setAttribute('aria-pressed','false');
    button.append(E('strong',item.title),E('span',`${Number(item.angleDeg).toFixed(2)}° rotation · ${asText(item.axis)}`));
    button.onclick=()=>catalogSelect(item);cardList.append(button);
  }
  const first=entries.find(item=>item.id===draft?.values?.presetId)||entries.find(item=>item.id===parentDefaults().presetId)||entries[0];
  catalogSelect(first,!restore);
}
function catalogSelect(item,forceDefaults=false){
  const previous=referenceDefaults(preset?.id);
  const onReference=previous&&Object.entries(previous).every(([k,v])=>Math.abs(form.elements.namedItem(k).valueAsNumber-v)<1e-10);
  preset=item;
  $('seed-field').hidden=item.id!=='bcc-sigma3-112';
  for(const button of cardList.querySelectorAll('button'))button.setAttribute('aria-pressed',String(button.dataset.preset===item.id));
  if(forceDefaults||onReference||!form.checkValidity())setDimensions();
  build();
}
function detail(name,value){panel.append(E('dt',name),E('dd',value));}
function describe(){
  const dims=model.bounds.hi.map((v,i)=>v-model.bounds.lo[i]);
  $('preview-title').textContent=preset.title;
  const count=model.atoms.length.toLocaleString();
  const sampled=previewAtoms.length!==model.atoms.length;
  $('count').textContent=sampled?`${count} atoms · ${previewAtoms.length.toLocaleString()} shown`:`${count} atoms`;
  const axes=`x × y × z = ${dims.map(v=>v.toFixed(2)).join(' × ')} Å`;
  panel.replaceChildren();
  detail('Parent crystal',parents[activeParent]);
  detail('Element',builtElement);
  detail('Phase reference',selectedMaterial()?.note);
  if(inCustom()){
    const options=settings();
    const info=model;
    const v=value=>Array.isArray(value)?'['+value.map(n=>Math.abs(n)<0.0005?'0':Number(n).toFixed(3)).join(', ')+']':null;
    detail('Grain B rotation',options.angleDeg.toFixed(2)+'° relative to A');
    const axis=v(info.axis);
    const normalA=v(info.normalA);
    const normalB=v(info.normalB);
    const type=info.boundaryCharacter;
    if(axis)detail('Rotation axis in A',axis);
    if(normalA)detail('Plane normal in A',normalA);
    if(normalB)detail('Plane normal in B',normalB);
    if(type){
      const classifications={'no-rotation':'No rotation',tilt:'Tilt',twist:'Twist',mixed:'Mixed tilt / twist'};
      detail('Constructed character',classifications[type]??type);
    }
    if(Number.isFinite(info.disorientationDeg))detail('Symmetry-reduced disorientation',info.disorientationDeg.toFixed(2)+'°');
    if(info.warnings?.length)detail('Orientation check',info.warnings.join(' '));
    if(activeParent==='HCP')detail('Lattice parameters',`a = ${builtA.toFixed(4)} Å, c = ${(builtA*options.cOverA).toFixed(4)} Å (c/a = ${options.cOverA.toFixed(4)})`);
  }else{
    detail('Construction rotation',`${Number(preset.angleDeg).toFixed(2)}°`);
    if(Number.isFinite(preset.disorientationDeg))detail(activeParent==='HCP'?'HCP disorientation':'Cubic disorientation',`${preset.disorientationDeg.toFixed(2)}°`);
    if(activeParent==='HCP'){
      detail('CSL index',`Σ${preset.sigma} for the Bravais translations; not all basis atoms must coincide`);
      detail('Lattice parameters',`a = ${builtA.toFixed(4)} Å, c = ${(builtA*axial.valueAsNumber).toFixed(4)} Å (c/a = ${axial.valueAsNumber.toFixed(4)})`);
      if(preset.id==='hcp-sigma13-0001')detail('In-plane CSL cell','Rectangular supercell of the basal-plane CSL');
      const bench=mgBenchmarks[preset.id];
      if(bench){
        detail('Mg validation reference (0 K)',bench.value+' mJ/m², Liu EAM, 2 × 2 × 6 reference cell. Not a result for your potential.');
        const link=E('a',bench.reported.replace(',', ' mJ/m²,')); link.href=bench.url; link.target='_blank'; link.rel='noopener noreferrer';
        detail('Published comparison',''); panel.lastElementChild.append(link);
      }
    }
    if(activeParent==='HCP'&&preset.plane2&&asText(preset.plane)!==asText(preset.plane2)){
      detail('Boundary planes',`Grain 1 (${asText(preset.plane)}), Grain 2 (${asText(preset.plane2)})`);
    }else detail('Boundary plane',asText(preset.plane));
    if(preset.id==='bcc-sigma3-112'){
      detail('Interface seed',seed.options[seed.selectedIndex].text);
      const shift=model.metadata?.polylab?.rigid_shift_grain_2_in_plane_fraction?.[0];
      if(Number.isFinite(shift))detail('Grain 2 x translation',`${shift.toFixed(2)} × one in-plane x repeat`);
    }
    detail('Rotation axis',`[${asText(preset.axis)}] along cell ${model.metadata.polylab.misorientation_axis_lab}`);
  }
  if(!inCustom()){
    const source=model.metadata.polylab.starting_geometry;
    detail('Starting geometry',source?'Derived from the '+source.potential+' validation cell. Minimize with your own potential.':'Ideal lattice geometry for these settings. Minimize with your own potential.');
  }
  detail('Cell dimensions',axes);
  detail('Cell axes','+y is normal to the boundary; z is in-plane depth.');
  detail('Boundary conditions',inCustom()?'Nonperiodic x, y, z; one interior interface':'Periodic x, y, z; y is the boundary normal');
  detail('Nominal interface positions',model.boundaryPositions.map(v=>v.toFixed(2)).join(', ')+' Å along y');
  if(Number.isFinite(model.minDistance))detail(inCustom()?'Closest pair':'Closest periodic pair',model.minDistance.toFixed(3)+' Å');
  if(Number.isSafeInteger(model.overlapRemovals))detail('Overlap removals',model.overlapRemovals.toLocaleString()+' atoms');
  detail('Atoms by grain',model.atoms.reduce((acc,atom)=>{acc[atom.grain-1]++;return acc;},[0,0]).map(n=>n.toLocaleString()).join(' / '));
  note.textContent=inCustom()?'Vectors are unit vectors in each grain’s orthonormal crystal frame, not Miller indices.':preset.description??'';
  canvas.setAttribute('aria-label',`${activeParent} ${preset.title}: ${count} atoms across two grains. ${axes}. Boundary normal +y; z is in-plane depth. ${sampled?'The preview renders a subset; exports contain every atom.':''}`);
}
let buildTimer;
function queueBuild(){markDraft();clearTimeout(buildTimer);buildTimer=setTimeout(()=>{if(form.checkValidity())build();},300);}
let workspaceInitialized=false;
function build(){
  if(workspaceInitialized&&window.SFStage?.workspace)localStorage.setItem(SFStage.draftKey()+':pendingGeometry','true');
  clearTimeout(buildTimer);
  if(!form.reportValidity())return;
  setOutputs(false);
  try{
    const config=settings();
    model=inCustom()?frames.custom(config):starter?starter.build(config,el.value,seed.value):frames.preset(config);
    if(selectedMaterial()?.kind==='custom')model={...model,customElement:el.value};
    model=exporter.applyChemistry(model,el.value,chemistry,Number($('chem-seed').value));
    builtA=config.a;
    builtElement=el.value;
    previewAtoms=sourceAtoms(model);
    changed=false;
    clearSiteResult(true);
    $('site-width').value=Number(builtA.toFixed(4));
    $('site-spacing').value=Number((0.16*builtA).toFixed(4));
    describe();
    say(exporter?'':'Preview is available, but the export module did not load.');
    setOutputs(true);schedule();
  }catch(error){
    model=null;previewAtoms=[];changed=false;clearSiteResult(true);$('count').textContent='';
    $('preview-title').textContent=preset.title;panel.replaceChildren();note.textContent='';
    canvas.setAttribute('aria-label','No valid bicrystal to preview');
    schedule();say(error.message||'The bicrystal could not be generated.');
  }
}
function setView(key,resetZoom=false){
  view=key;fitView=key;angles=views[key].slice();
  for(const button of viewButtons)button.setAttribute('aria-pressed',String(button.dataset.view===key));
  if(resetZoom)zoom=1;
  schedule();
}
function changeZoom(factor){zoom=Math.min(8,Math.max(.25,zoom*factor));schedule();}
function schedule(){if(frame)cancelAnimationFrame(frame);frame=requestAnimationFrame(draw);}
function draw(){
  frame=0;
  const ctx=canvas.getContext('2d');
  if(!ctx)return;
  const r=canvas.getBoundingClientRect(), w=r.width, h=r.height;
  if(w<1||h<1)return;
  const dpr=Math.min(devicePixelRatio||1,2);
  const bw=Math.round(w*dpr), bh=Math.round(h*dpr);
  if(canvas.width!==bw||canvas.height!==bh){canvas.width=bw;canvas.height=bh;}
  ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
  if(!model)return;
  const display=siteSnapshot&&$('site-overlay').checked?siteSnapshot:model;
  const lo=display.bounds.lo, hi=display.bounds.hi;
  const cx=(lo[0]+hi[0])/2, cy=(lo[1]+hi[1])/2, cz=(lo[2]+hi[2])/2;
  const a=angles[0], b=angles[1], sa=Math.sin(a), ca=Math.cos(a), sb=Math.sin(b), cb=Math.cos(b);
  const raw=(x,y,z)=>{
    x-=cx;y-=cy;z-=cz;
    const q=x*sa+y*ca;
    return [x*ca-y*sa,z*cb-q*sb,q*cb+z*sb];
  };
  const corners=[];
  for(const x of [lo[0],hi[0]])for(const y of [lo[1],hi[1]])for(const z of [lo[2],hi[2]])corners.push(raw(x,y,z));
  // Fit each named view once; drag changes orientation, not magnification.
  const [fitA,fitB]=views[fitView];
  const spans=hi.map((v,i)=>v-lo[i]);
  const fitWidth=Math.abs(Math.cos(fitA))*spans[0]+Math.abs(Math.sin(fitA))*spans[1];
  const fitHeight=Math.abs(Math.sin(fitB))*(Math.abs(Math.sin(fitA))*spans[0]+Math.abs(Math.cos(fitA))*spans[1])+Math.abs(Math.cos(fitB))*spans[2];
  const scale=zoom*Math.min((w-54)/fitWidth,(h-58)/fitHeight);
  const px=p=>[w/2+p[0]*scale,h/2-p[1]*scale];
  const path=(points,close=false)=>{
    ctx.beginPath();
    points.map(px).forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));
    if(close)ctx.closePath();
  };
  const plane=y=>[raw(lo[0],y,lo[2]),raw(hi[0],y,lo[2]),raw(hi[0],y,hi[2]),raw(lo[0],y,hi[2])];
  const half=display.boundaryPositions.at(-1);
  const faceOn=view==='xz';
  if(!faceOn){
    path(plane(half),true);
    ctx.fillStyle='rgba(39,115,91,.11)';ctx.fill();
  }
  ctx.lineWidth=1;ctx.strokeStyle='#a1adbf';
  for(let i=0;i<8;i++)for(const bit of [1,2,4]){
    const j=i^bit;if(i<j){path([corners[i],corners[j]]);ctx.stroke();}
  }
  const projected=(display===model?previewAtoms:sourceAtoms(display)).map(({x,y,z,grain,species})=>({p:raw(x,y,z),grain,species}));
  projected.sort((a,b)=>a.p[2]-b.p[2]);
  const radius=Math.max(1.25,Math.min(4.2,scale*builtA*.17));
  for(const {p,grain,species} of projected){
    const [x,y]=px(p);
    if(x< -radius||y< -radius||x>w+radius||y>h+radius)continue;
    ctx.fillStyle=model.chemistry?.species.length>1&&species?['#426f9a','#ab6038','#317766','#9765a2','#a58a36'][model.chemistry.species.indexOf(species)%5]:colors[grain-1]||colors[0];ctx.globalAlpha=.82;
    ctx.beginPath();ctx.arc(x,y,radius,0,2*Math.PI);ctx.fill();
  }
  ctx.globalAlpha=1;
  if(!faceOn){
    ctx.strokeStyle='#27735b';ctx.lineWidth=1.6;path(plane(half),true);ctx.stroke();
    if(display.boundaryPositions.length===2){
      ctx.setLineDash([5,4]);ctx.strokeStyle='#69768a';ctx.lineWidth=1.25;
      for(const y of [display.boundaryPositions[0],hi[1]]){path(plane(y),true);ctx.stroke();}
      ctx.setLineDash([]);
    }
  }
  if(siteResult&&$('site-overlay').checked){
    const boundaries=siteResult.sites.filter(p=>p.region==='grain-boundary').slice(0,550);
    const interior=siteResult.sites.filter(p=>p.region==='grain-interior').slice(0,300);
    for(const q of [...interior,...boundaries]){
      const [x,y]=px(raw(...q.position_A));
      ctx.beginPath();ctx.arc(x,y,q.region==='grain-boundary'?3.6:2.5,0,2*Math.PI);
      ctx.fillStyle=q.region==='grain-boundary'?'#ae245b':'#317766';ctx.fill();
      ctx.lineWidth=0.9;ctx.strokeStyle='#fff';ctx.stroke();
    }
  }
  // Screen-space triad is projected with the same orientation as the cell.
  drawAxes(ctx,w,h,raw,[cx,cy,cz]);
  if(faceOn){
    ctx.fillStyle='#526477';ctx.font='12px system-ui';ctx.fillText(model.boundaryPositions.length===2?'Looking along y: the two interfaces overlap in projection.':'Looking along y, perpendicular to the interior interface.',12,18);
  }
}
function drawAxes(ctx,w,h,raw,center){
  const x0=w-40,y0=h-36, arm=21;
  ctx.beginPath();ctx.arc(x0,y0,32,0,Math.PI*2);ctx.fillStyle='rgba(255,255,255,.88)';ctx.fill();
  ctx.font='bold 11px system-ui';ctx.textAlign='center';ctx.textBaseline='middle';ctx.lineWidth=1.6;
  let collapsed=0;
  ['x','y','z'].forEach((axis,i)=>{
    const [dx,dy]=raw(...center.map((v,j)=>v+(i===j?1:0)));
    const length=Math.hypot(dx,dy);
    ctx.strokeStyle=ctx.fillStyle=['#a13232','#2b6745','#275e99'][i];
    if(length<.12){
      ctx.beginPath();ctx.arc(x0,y0,2.6,0,Math.PI*2);ctx.stroke();
      ctx.fillText(axis,x0-14,y0+15+collapsed*10);collapsed++;
    }else{
      ctx.beginPath();ctx.moveTo(x0,y0);ctx.lineTo(x0+dx*arm,y0-dy*arm);ctx.stroke();
      ctx.fillText(axis,x0+dx*(arm+7)/Math.max(length,.78),y0-dy*(arm+7)/Math.max(length,.78));
    }
  });
  ctx.textAlign='start';ctx.textBaseline='alphabetic';
}
function clearSiteResult(clearSnapshot=false){
  siteEpoch++;siteWorker?.terminate();siteWorker=null;siteResult=null;
  if(clearSnapshot){
    siteSnapshot=null;$('site-dump').value='';$('site-clear').hidden=true;
    $('site-source').textContent='Using the current starting geometry. A snapshot is used only for site finding; it does not replace the structure export.';
  }
  refreshSiteScope();
  $('site-find').disabled=!model||changed||!interstitial;
  $('site-download').disabled=true;$('site-results').hidden=true;
  $('site-results').replaceChildren();$('site-status').textContent='';
  schedule();
}
function finishScan(result){
  siteResult=result;
  const byRegion=key=>result.sites.filter(s=>s.region===key);
  const gb=byRegion('grain-boundary'),bulk=byRegion('grain-interior');
  const panel=$('site-results');panel.hidden=false;
  $('site-status').textContent=result.search.ignore_pbc_gb
    ? gb.length+' central grain boundary · periodic seam and grain interior excluded · no occupied sites.'
    : `${gb.length} grain boundary · ${bulk.length} grain interior · no occupied sites.`;
  panel.append(E('p','Pink: grain boundary. Green: grain interior. Only the highest-clearance markers are shown for large sets.'));
  panel.append(E('p','Ideal bulk nearest-host distances: '+result.bulk_references.map(r=>r.name+' '+r.radius_A.toFixed(3)+' Å').join(' · ')));
  if(result.search.include_grain_interior&&!bulk.length)panel.append(E('p','No interior comparison sites were found. Increase the normal cell thickness or narrow the boundary search band.'));
  for(const [title,sites] of [['Boundary candidates',gb],['Grain-interior candidates',bulk]]){
    if(!sites.length)continue;
    const head=E('h3',title+' · largest clearances'), list=E('ul');list.className='site-list';
    for(const s of sites.slice(0,5)){
      let label=`${s.id}: ${s.clearance_A.toFixed(3)} Å at (${s.position_A.map(x=>x.toFixed(2)).join(', ')})`;
      if(s.bulk_geometry_match)label+=' · '+s.bulk_geometry_match+'-like';
      if(s.neighbor_grains.length>1)label+=' · both grains in first shell';
      list.append(E('li',label));
    }
    panel.append(head,list);
  }
  $('site-download').disabled=!result.sites.length;schedule();
}
$('site-form').onsubmit=event=>{
  event.preventDefault();
  if(!model||changed||!interstitial)return;
  clearSiteResult();
  const token=siteEpoch, source={...(siteSnapshot??model),hostElement:builtElement};
  const options={halfWidth:$('site-width').valueAsNumber,spacing:$('site-spacing').valueAsNumber,bulk:$('site-bulk').checked,ignorePbcGb:ignoresPbcGb()};
  $('site-find').disabled=true;$('site-status').textContent='Searching for empty pockets…';
  const settle=(payload)=>{
    if(siteEpoch!==token)return;
    siteWorker?.terminate();siteWorker=null;$('site-find').disabled=false;
    if(payload.error){$('site-status').textContent=payload.error;return;}
    finishScan(payload.result);
  };
  const fallback=()=>setTimeout(()=>{
    if(siteEpoch!==token)return;
    try { settle({result:interstitial.scan(source,options)}); }
    catch(error){ settle({error:error.message}); }
  },0);
  try{
    siteWorker=new Worker('interstitial-worker.js?v=poly-pbc-gb1');
    siteWorker.onmessage=e=>settle(e.data);
    siteWorker.onerror=e=>{e.preventDefault();if(siteEpoch!==token)return;siteWorker?.terminate();siteWorker=null;fallback();};
    siteWorker.postMessage({model:source,options});
  }catch{fallback();}
};
for(const key of ['site-width','site-spacing','site-bulk','site-ignore-pbc-gb'])$(key).oninput=()=>clearSiteResult();
$('site-overlay').onchange=schedule;
$('site-clear').onclick=()=>clearSiteResult(true);
$('site-dump').onchange=async()=>{
  const file=$('site-dump').files[0],base=model;
  if(!file||!base||changed||!interstitial)return;
  clearSiteResult(true);
  const token=siteEpoch;
  try{
    if(file.size>20*1024*1024)throw Error('Use a single dump frame under 20 MiB.');
    const contents=await file.text();
    if(token!==siteEpoch)return;
    siteSnapshot=interstitial.readDump(base,contents,file.name);
    $('site-source').textContent='Site search uses '+file.name+' (step '+siteSnapshot.source.timestep+'). Verify the nominal interface positions after relaxation. Import the exact relaxed host separately in downstream tools before using this site catalog.';
    $('site-clear').hidden=false;schedule();
  }catch(error){if(token===siteEpoch)$('site-status').textContent=error.message;}
};
$('site-download').onclick=()=>{
  if(!siteResult)return;
  const a=E('a');a.download='polylab-interstitial-sites.json';
  a.href=URL.createObjectURL(new Blob([JSON.stringify(siteResult,null,2)+'\n'],{type:'application/json'}));a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),1000);
};
for(const button of parentButtons)button.onclick=()=>setParent(button.dataset.parent);
for(const button of modeButtons)button.onclick=()=>setMode(button.dataset.mode);
for(const name of orientationKeys)form.elements.namedItem(name).disabled=true;
$('geometry-mode').onchange=e=>setMode(e.target.value);
$('custom-controls').addEventListener('input',queueBuild);
form.addEventListener('input',e=>{if(e.target!==allowCustom&&!e.target.closest('.poly-elements'))queueBuild();});
form.onsubmit=e=>{e.preventDefault();build();};
el.onchange=()=>{
  const reference=referenceDefaults(preset?.id);
  setNumber('a',reference?.a??defaultA());
  if(activeParent==='HCP')setNumber('cOverA',reference?.cOverA??defaultAxial());
  renderChem();refreshElementTable();
  if(selectedMaterial()?.kind==='custom'){
    markDraft();
    say('Enter a lattice parameter for this custom prototype, then update the preview.');
    form.elements.a.focus();
    return;
  }
  build();
};
allowCustom.onchange=()=>{
  const previous=el.value;
  setElementOptions(activeParent,previous);
  if(el.value!==previous){delete chemistry.alloy[el.value];chemistry.interstitial=chemistry.interstitial.filter(s=>s!==el.value);el.onchange();}else refreshElementTable();
};
seed.onchange=()=>build();
$('reset-cell').onclick=()=>{seed.value='benchmark';setDimensions();build();};
for(const b of viewButtons)b.onclick=()=>setView(b.dataset.view);
$('zoom-in').onclick=()=>changeZoom(1.18);
$('zoom-out').onclick=()=>changeZoom(1/1.18);
$('reset-view').onclick=()=>setView(defaultView,true);
canvas.addEventListener('pointerdown',e=>{
  if(e.button!==0||!e.isPrimary)return;
  pointer={x:e.clientX,y:e.clientY,id:e.pointerId};
  canvas.setPointerCapture(e.pointerId);
});
canvas.addEventListener('pointermove',e=>{
  if(pointer?.id!==e.pointerId)return;
  view='orbit';
  for(const v of viewButtons)v.setAttribute('aria-pressed','false');
  angles=[angles[0]+(e.clientX-pointer.x)*0.01,angles[1]+(e.clientY-pointer.y)*0.01];
  pointer={x:e.clientX,y:e.clientY,id:e.pointerId};schedule();
});
for(const type of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(type,()=>{pointer=null;});
canvas.addEventListener('wheel',e=>{
  e.preventDefault();
  const delta=e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?canvas.clientHeight:1);
  changeZoom(Math.exp(-delta*.001));
},{passive:false});
if(window.ResizeObserver)new ResizeObserver(schedule).observe($('preview'));
else window.addEventListener('resize',schedule);
async function submit(kind){
  if(!model||changed||!exporter)return;
  if(kind==='continue'&&$('site-find').disabled&&$('site-status').textContent==='Searching for empty pockets…'){say('Wait for the void-site search to finish before continuing.');return;}
  if(kind==='continue'&&siteSnapshot&&siteResult?.sites.length&&!confirm('These sites were found on a separate snapshot. The starting geometry will be transferred without its catalog. Download the catalog and import the exact snapshot in Simulation Designer to use those sites. Continue?'))return;
  const stage=++latestStage;
  const options={ignorePbcGb:ignoresPbcGb(),voidSearchHalfWidthA:$('site-width').valueAsNumber};
  // A separately imported relaxed snapshot is not the exported structure.
  // Do not attach its catalog to a different host, even at the same size.
  if(kind==='continue'&&!siteSnapshot&&siteResult?.sites.length)options.mcSiteManifest=siteResult;
  try{
    if(kind==='continue'){
      setOutputs(false);await exporter.continueToDesigner(model,builtElement,options);
    }else if(kind==='diffusion'){
      setOutputs(false);
      const out=exporter.serialize(model,builtElement,options);
      await SFProjectChemistry.checkData(new File([out.data],out.name+'.data'),out.metadata);
      await window.DLStore.putDiffusion({data:new File([out.data],out.name+'.data',{type:'text/plain'}),metadata:out.metadata,configuration_origin:'polyLab bicrystal'});
      location.href=window.SFStage?.valid?SFStage.href('diffusion/index.html?handoff=1'):new URL('../diffusion/index.html?handoff=1',location.href).href;
    }else await exporter.download(kind,model,builtElement,options);
  }catch(error){if(stage===latestStage)say(error.message||'Could not export the prepared structure.');}
  finally{if(stage===latestStage)setOutputs(!!model&&!changed);}
}
for(const b of outputButtons)b.onclick=()=>submit(b.dataset.export??'continue');
// A project stage owns its own lab draft. Only the same lab's earlier settings are eligible.
const research=window.SFStage?.valid, inherited=research?SFStage.labDraft('polylab'):null;
if(inherited?.drafts&&Array.isArray(inherited.drafts)){
 for(const entry of inherited.drafts)if(Array.isArray(entry)&&typeof entry[0]==='string'&&entry[1]?.values)drafts.set(entry[0],entry[1]);
 allowCustom.checked=!!inherited.allowCustom;
}
const projectHost=!inherited&&SFProjectChemistry.context()?SFProjectChemistry.initialHost(SFProjectChemistry.context().plan.elements,materials):null;
setParent(['FCC','BCC','HCP'].includes(inherited?.parent)?inherited.parent:projectHost?.parent||'FCC',projectHost?.element);
SFProjectChemistry.mountLab({apply(recipe){
 if(!Array.from(el.options).some(o=>o.value===recipe.host))throw Error('Choose a compatible parent element and lattice in PolyLab before applying this preset.');
 if(Object.keys(recipe.composition).some(e=>chemistry.interstitial.includes(e)))throw Error('Remove overlapping reserved interstitial species before applying this preset.');
 markDraft();const changedHost=el.value!==recipe.host;el.value=recipe.host;chemistry.alloy=Object.fromEntries(Object.entries(recipe.composition).filter(([e])=>e!==recipe.host));
 if(changedHost)el.onchange();else{renderChem();refreshElementTable();build();}
}});
if(inherited?.mode==='custom')setMode('custom');
workspaceInitialized=true;
if(research){
 const remember=()=>{try{saveDraft();localStorage.setItem(SFStage.draftKey()+':polylab',JSON.stringify({parent:activeParent,mode,allowCustom:allowCustom.checked,drafts:[...drafts]}))}catch(e){say('Could not save polyLab settings: '+e.message)}};
 remember();document.addEventListener('input',remember);document.addEventListener('change',remember);document.addEventListener('click',()=>queueMicrotask(remember));window.addEventListener('pagehide',remember);
}
})();
