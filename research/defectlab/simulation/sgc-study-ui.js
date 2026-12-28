(function(root){
'use strict';
const lib=root.SFSGCStudy;
function render(card,s,{typeName,refresh,update,manualBulk,atomCount,replicas}){
 const d=document.createElement('div');d.className='sgc-study';card.append(d);
 const el=(tag,text,parent=d)=>{const x=document.createElement(tag);x.textContent=text;parent.append(x);return x};
 const o={...lib.defaults(),...s.sgcStudy},cal=o.mode==='calibrate',auto=o.mode==='probe',guided=o.mode==='guided',discovery=auto||guided;
 const names=(s.active_types??[]).filter(t=>t!==s.reference_type).map(typeName);
 const change=(fields,rerender=false)=>{s.sgcStudy={...lib.defaults(),...s.sgcStudy,...fields};if(rerender)refresh();else{update();preview();}};
 function chooseMode(mode){
  const wasDiscovery=['probe','guided'].includes(o.mode),nextDiscovery=['probe','guided'].includes(mode),fields={mode,...(mode!==o.mode&&(mode==='calibrate'||o.mode==='calibrate')?{values:''}:{}),...(mode==='known'&&names.length!==1?{entry:'list'}:{})};
  if(s.kind==='hybrid_c_sgc'&&wasDiscovery!==nextDiscovery){
   if(nextDiscovery){fields.productionSwapShare=s.swap_move_fraction;s.swap_move_fraction=.2;}
   else{s.swap_move_fraction=o.productionSwapShare??.5;}
  }
  change(fields,true);
 }
 function tile(parent,active,title,description,click,disabled=false){const b=el('button','',parent);b.type='button';b.disabled=disabled;b.setAttribute('aria-pressed',String(active));el('strong',title,b);el('small',description,b);b.onclick=click;return b}
 const tiles=el('div','');tiles.className='ensemble-tiles sgc-mode-tiles';
 for(const [mode,title,desc] of [
  ['known','Prescribed Δμ','Enter a value, list or signed range'],
  ['probe','Energy-probe sweep','Estimate both dilute limits using your potential on the compute system'],
  ['guided','Knowledge-guided sweep','Predict Δμ for evenly spaced target compositions'],
  ['calibrate','Target composition','Adaptive calibration with independent confirmation']
 ])tile(tiles,o.mode===mode,title,desc,()=>chooseMode(mode),['probe','guided'].includes(mode)&&names.length!==1);
 el('small',cal?'Initialization: the first replica uses the relaxed input configuration; remaining replicas are randomized toward the target composition.':guided?'Initialization: compatible knowledge-guided conditions can start replicas around predicted compositions. This is an initial guess, not an equilibrium constraint.':'Initialization: each replica starts from the supplied composition. The chemical potential controls subsequent transmutation, not a fixed target composition.');
 if(names.length!==1)el('small','Automatic discovery is currently binary only. Prescribed multicomponent vectors and calibration remain available.');
 const known=o.mode==='known',body=known?el('details',''):d;
 if(known){body.open=!!(o.temperatures||o.values||o.entry==='range');el('summary','Temperature / Δμ sweep (optional)',body)}
 function field(parent,label,key,placeholder,type='text',step='any'){
  const row=el('label',label,parent),x=el('input','',row);x.type=type;x.placeholder=placeholder;x.value=o[key]??'';if(type==='number')x.step=step;
  x.oninput=()=>change({[key]:type==='number'?x.valueAsNumber:x.value});return x;
 }
 field(body,'Temperatures (K), comma separated','temperatures','Use MC temperature above');
 if(known&&names.length===1){
  const modes=el('div','',body);modes.className='ensemble-tiles sgc-mode-tiles';
  tile(modes,o.entry!=='range','Values','Single value or explicit list',()=>change({entry:'list'},true));
  tile(modes,o.entry==='range','Evenly spaced range','Lower bound, upper bound and count',()=>change({entry:'range'},true));
 }
 const grid=el('div','',body);grid.className='sgc-mu-grid';
 if(known&&o.entry==='range'){
  field(grid,'Lower Δμ (eV)','rangeMin','-0.5','number');field(grid,'Upper Δμ (eV)','rangeMax','0.5','number');field(grid,'Number of Δμ points','points','9','number','1');
 }else if(!discovery){
  field(body,(cal?'Target at.%: ':'Δμ (eV): ')+names.join(', '),'values',names.length===1?(cal?'10, 20, 25':'-0.25, -0.10, 0'):(cal?'10, 20; 15, 25':'-0.2, 0.1; -0.1, 0.2'));
  el('small',names.length>1?'Each semicolon-separated row is one vector in the displayed species order. All temperatures are paired with every row.':'All temperatures are paired with every listed value.',body);
 }else{
  field(grid,guided?'Number of target compositions per temperature':'Number of Δμ points per temperature','points','9','number','1');
  if(guided){
   field(grid,names[0]+' lower target (at.%)','guideLow','5','number');field(grid,names[0]+' upper target (at.%)','guideHigh','30','number');
   const starts=el('div','',body);starts.className='ensemble-tiles sgc-mode-tiles';
   tile(starts,o.initializeNearTarget!==false,'Target-centered starts','Random independent species assignments; replicas span ±2 at.% around each target.',()=>change({initializeNearTarget:true},true));
   tile(starts,o.initializeNearTarget===false,'Supplied composition','Keep the original species assignments for controlled comparisons.',()=>change({initializeNearTarget:false},true));
   el('small','The shared relaxed geometry remains fixed; starting compositions are not constraints on the MC moves.',body);
   el('small','The library is consulted at job export using exact input fingerprints and temperature. Targets are evenly spaced in composition; predicted Δμ values usually are not evenly spaced. Nonmonotonic measurements may be pooled for exploratory guidance, with warnings. Unbracketed targets and ambiguous plateaus are rejected. Predictions do not certify equilibrium.',body);
  }else el('small','The compute system calculates forward and reverse dilute transmutation costs on your fixed bulk geometry. It pads the signed range by a temperature-dependent margin; no assumption about the sign of Δμ. All production replicas restart from the original structure.',body);
 }
 if(cal){
  el('small','Recommended after a discovery sweep. One shared zero-pressure isotropic CG relaxation before the study; coordinates and volume are frozen afterward. Calibration can be substantially more expensive than prescribed sweeps.',body);
  const budget=el('p','',body);budget.className='muted';budget.dataset.calibrationBudget='true';
  const advanced=el('details','',body);advanced.open=true;el('summary','Sampling and convergence settings',advanced);
  const controls=el('div','',advanced);controls.className='sgc-mu-grid';
  field(controls,'Burn-in attempted moves per atom / iteration','burn','10','number','1').min='0';field(controls,'Production attempted moves per atom / iteration','production','30','number','1').min='1';
  field(controls,'Maximum iterations','iterations','10','number','1').min='1';field(controls,'Composition tolerance (at.%)','tolerance','1','number');field(controls,'Maximum Δμ change (eV)','step','0.05','number');field(controls,'Initial Δμ override (eV): '+names.join(', '),'initialMu','Automatic (recommended)');
  el('small','Each attempted move per atom corresponds to one sweep: '+(atomCount??0).toLocaleString()+' trial moves. Automatic calibration seeds require compatible screened or confirmed records; otherwise use a dilute estimate.',advanced);
  el('small','Burn-in discards initial transients. Production collects composition statistics after burn-in. Scalar composition is recorded up to 20 times per sweep (maximum 10,000 samples per chain per trial); no atomic snapshots are necessary. Start with 10 burn-in and 30 production sweeps, then increase both if composition drifts or replicas disagree. Low temperatures and ordering may require much longer runs.',advanced);
  el('small','Binary calibration watchdog: after at least seven sweeps, sustained deviations greater than 20 percentage points across three consecutive sweeps in every replica can reject a trial early. Disagreement triggers full sampling. Rejected trials never certify equilibrium.',advanced);
  const recommendation=el('button','Apply recommended starting settings',advanced);recommendation.type='button';recommendation.onclick=()=>change({burn:10,production:30,iterations:10},true);
  const sampling=el('p','',advanced);sampling.setAttribute('role','status');
  el('small','Automatic blocks span approximately 2–8 sweeps at the default cadence. At least 12 complete blocks total and 2 per replica are required. Passing this minimum is not evidence of equilibrium. Each species must pass the correlated ESS and replica agreement screens before an update or confirmation. Prefer a discovery sweep or compatible library seed before calibration.',advanced);
  function estimate(){const current={...lib.defaults(),...s.sgcStudy},n=atomCount??0,r=replicas?.()??1,per=(current.burn+current.production)*n*r;const b=lib.samplingBudget(current.production,r);sampling.textContent=b.minimumProduction===null?'Choose 2–16 replicas and a positive integer production length.':(b.valid?'Minimum sampling satisfied: ':'Insufficient sampling: ')+b.total+' complete blocks ('+b.perReplica+' per replica, '+b.block+' snapshots per block). Minimum production: '+b.minimumProduction+' sweeps. '+(b.valid?'Check equilibration and replica agreement.':'Increase production before export.');sampling.style.color=b.valid?'':'#b45309';budget.textContent=per.toLocaleString()+' attempted moves per iteration across '+r+' replicas · up to '+(per*current.iterations).toLocaleString()+' per condition.';}
  estimate();d.addEventListener('input',estimate);
 }
 if((cal||discovery)&&manualBulk){const b=el('button','Confirm defect-free bulk',body);b.type='button';b.setAttribute('aria-pressed',String(o.confirmBulk));b.onclick=()=>{change({confirmBulk:!s.sgcStudy?.confirmBulk});b.setAttribute('aria-pressed',String(s.sgcStudy.confirmBulk))}}
 const status=el('p','',body);status.className='muted';status.setAttribute('role','status');
 function preview(){try{const c=lib.expand(s),r=replicas?.()??1;status.textContent=c?c.length+' condition'+(c.length===1?'':'s')+(cal?' · adaptive sampling, 2–16 replicas per condition':' · '+c.length*r+' independent production runs'):'Single temperature and Δμ from the MC settings.'}catch(e){status.textContent=e.message}}
 preview();return cal||discovery||o.entry==='range';
}
root.SFSGCStudyUI={render};
})(globalThis);

