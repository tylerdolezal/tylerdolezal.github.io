/* One element-picker layout for CrystalLab, DisloLab and PolyLab.
   The host owns chemistry, selection limits, and reference parameters. */
(function(root){
'use strict';
const cols=Array.from({length:18},(_,i)=>i+1), positions=[];
[[1,18],[1,2,13,14,15,16,17,18],[1,2,13,14,15,16,17,18],cols,cols]
 .forEach((row,i)=>row.forEach(col=>positions.push(Object.freeze([i+1,col]))));
for(let row=6;row<=7;row++){
 positions.push(Object.freeze([row,1]),Object.freeze([row,2]));
 for(let i=0;i<15;i++)positions.push(Object.freeze([row+3,i+3]));
 for(let col=4;col<=18;col++)positions.push(Object.freeze([row,col]));
}
Object.freeze(positions);
const stateByHost=new WeakMap();
function legend(host){
 const key=host.ownerDocument.createElement('p');
 key.className='element-key';
 for(const [name,label] of [['ambient','Near ambient'],['alternate','Alternate phase']]){
  const swatch=host.ownerDocument.createElement('span');
  swatch.className='element-'+name;swatch.textContent=label;key.append(swatch);
 }
 host.append(key);return key;
}
function mount(host,{label='Select elements',onPick,id,describedBy,symbols=root.PolyLabElements?.symbolsByNumber}={}){
 if(!Array.isArray(symbols)||symbols.length!==positions.length||new Set(symbols).size!==positions.length)
  throw Error('The periodic table requires 118 distinct symbols in atomic-number order.');
 if(typeof onPick!=='function')throw Error('The periodic table needs an element selection handler.');
 const previous=stateByHost.get(host);
 const doc=host.ownerDocument,wrapper=doc.createElement('div'),table=doc.createElement('div');
 wrapper.className='sf-ptable-wrap';table.className='sf-ptable';
 table.setAttribute('role','group');table.setAttribute('aria-label',label);
 if(id)table.id=id;
 if(describedBy)table.setAttribute('aria-describedby',describedBy);
 wrapper.append(table);host.append(wrapper);
 const state={left:previous?.left??0,focus:null};
 let restore=previous?.focus??null;
 stateByHost.set(host,state);
 wrapper.addEventListener('scroll',()=>{if(wrapper.isConnected)state.left=wrapper.scrollLeft;},{passive:true});
 const buttons=new Map();
 symbols.forEach((symbol,index)=>{
  const button=doc.createElement('button'),[row,col]=positions[index];
  button.type='button';button.textContent=symbol;button.dataset.element=symbol;
  button.style.gridRow=String(row);button.style.gridColumn=String(col);
  button.addEventListener('click',()=>{
   state.left=wrapper.scrollLeft;state.focus=symbol;
   try{onPick(symbol);}finally{state.focus=null;}
  });
  buttons.set(symbol,button);table.append(button);
 });
 const center=symbol=>{
  const button=buttons.get(symbol);
  if(!button||!wrapper.isConnected)return;
  const b=button.getBoundingClientRect(),w=wrapper.getBoundingClientRect();
  wrapper.scrollLeft+=b.left+b.width/2-w.left-wrapper.clientWidth/2;
  state.left=wrapper.scrollLeft;
 };
 if(state.left)wrapper.scrollLeft=state.left;
 function refresh(stateFor,{centerOn}={}){
  const domain=root.SFStage?.workspace&&root.SFStage?.valid?root.SFStage.get()?.plan?.elements:[];
  for(const [symbol,button] of buttons){
   const s=stateFor(symbol)??{};
   button.disabled=!!s.disabled;
   button.setAttribute('aria-pressed',String(!!s.selected));
   button.dataset.phase=s.phase??'';
   const suggested=Array.isArray(domain)&&domain.includes(symbol);
   button.style.boxShadow=suggested&&!s.selected&&!s.disabled?'inset 0 -3px #388878':'';
   button.title=[s.title,suggested?'Project chemical domain':''].filter(Boolean).join(' · ');
   if(s.title)button.setAttribute('aria-description',s.title);else button.removeAttribute('aria-description');
   if(s.selected&&s.color)button.style.setProperty('--sf-element-selected',s.color);
   else button.style.removeProperty('--sf-element-selected');
   button.classList.toggle('sf-ptable-assigned',!!(s.selected&&s.color));
  }
  if(restore){
   const button=buttons.get(restore);restore=null;
   if(button&&!button.disabled)button.focus({preventScroll:true});
  }
  if(centerOn&&doc.defaultView)doc.defaultView.requestAnimationFrame(()=>center(centerOn));
 }
 return {refresh,wrapper,table};
}
const api=Object.freeze({mount,legend,positions});
root.SFPeriodicTable=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
