(function(root){
'use strict';
const lib=root.SFSGCStudy;
function render(card,s,{typeName,refresh,update,manualBulk,atomCount,replicas}){
 const d=document.createElement('div');d.className='sgc-study';card.append(d);
 const el=(tag,text,parent=d)=>{const x=document.createElement(tag);x.textContent=text;parent.append(x);return x};
 const o=s.sgcStudy??lib.defaults(),cal=o.mode==='calibrate';
 const tiles=el('div','');tiles.className='ensemble-tiles sgc-mode-tiles';
 for(const [mode,title,description] of [['known','Known Δμ','Run at prescribed chemical potentials'],['calibrate','Calibrate Δμ','Find chemical potentials for target compositions']]){
  const button=el('button','',tiles);button.type='button';button.setAttribute('aria-pressed',String(o.mode===mode));el('strong',title,button);el('small',description,button);
  button.onclick=()=>{s.sgcStudy={...lib.defaults(),mode};refresh()};
 }
 const names=(s.active_types??[]).filter(t=>t!==s.reference_type).map(typeName);
 const body=cal?d:el('details','');if(!cal){body.open=!!(o.temperatures||o.values);el('summary','Temperature / Δμ sweep (optional)',body)}
 function field(parent,label,key,placeholder,type='text',step='any'){
  const row=el('label',label,parent),x=el('input','',row);x.type=type;x.placeholder=placeholder;x.value=o[key]??'';if(type==='number')x.step=step;
  x.oninput=()=>{s.sgcStudy={...lib.defaults(),...s.sgcStudy,[key]:type==='number'?x.valueAsNumber:x.value};update();preview()};return x;
 }
 field(body,'Temperatures (K), comma separated','temperatures','Use MC temperature above');
 field(body,(cal?'Target at.%: ':'Δμ (eV): ')+names.join(', '),'values',names.length===1?(cal?'10, 20, 25':'-0.25, -0.10, 0'):(cal?'10, 20; 15, 25':'-0.2, 0.1; -0.1, 0.2'));
 el('small',names.length>1?'Each semicolon-separated row is one vector in the displayed species order. All temperatures are paired with every row.':'All temperatures are paired with every listed value.',body);
 if(cal){
  el('small','Reference composition is the remainder. Calibration automatically runs one fixed-volume CG relaxation per condition, then freezes the atomic coordinates.',body);
  const budget=el('p','',body);budget.className='muted';budget.dataset.calibrationBudget='true';
  function estimate(){const current={...lib.defaults(),...s.sgcStudy},n=atomCount??0,r=replicas?.()??1;budget.textContent='Per condition and iteration: '+((current.burn+current.production)*n*r).toLocaleString()+' attempted moves across '+r+' sampling replicas. Allow wall time for multiple iterations.';}
  estimate();d.addEventListener('input',estimate);

  const advanced=el('details','',body);el('summary','Sampling and convergence settings',advanced);
  const grid=el('div','',advanced);grid.className='sgc-mu-grid';
  field(grid,'Burn-in sweeps / iteration','burn','24','number','1');field(grid,'Production sweeps / iteration','production','120','number','1');
  field(grid,'Maximum iterations','iterations','12','number','1');field(grid,'Composition tolerance (at.%)','tolerance','1','number');field(grid,'Maximum Δμ change (eV)','step','0.05','number');field(grid,'Initial Δμ override (eV): '+names.join(', '),'initialMu','Automatic (recommended)');
  el('small','Automatic: reuse a compatible local calibration or stationary SGC record near the target (same inputs and temperature) if available, otherwise estimate dilute substitution costs + ideal mixing. The estimate is only a starting point; convergence still requires independent confirmation.',advanced);
  if(manualBulk){const b=el('button','Confirm defect-free bulk',body);b.type='button';b.setAttribute('aria-pressed',String(o.confirmBulk));b.onclick=()=>{s.sgcStudy={...lib.defaults(),...s.sgcStudy,confirmBulk:!s.sgcStudy?.confirmBulk};b.setAttribute('aria-pressed',String(s.sgcStudy.confirmBulk));update()}}
 }
 const status=el('p','',body);status.className='muted';status.setAttribute('role','status');
 function preview(){try{const c=lib.expand(s);status.textContent=c?c.length+' condition'+(c.length===1?'':'s')+(cal?' · adaptive sampling, 2–16 replicas per condition':' · independent production replicas per condition'):'Single temperature and Δμ from the MC settings.'}catch(e){status.textContent=e.message}}
 preview();return cal;
}
root.SFSGCStudyUI={render};
})(globalThis);
