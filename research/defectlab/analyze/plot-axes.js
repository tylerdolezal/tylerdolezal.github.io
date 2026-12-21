/* Shared scientific axes. Rounds display limits, never the underlying samples. */
(function(root){
'use strict';
const NS='http://www.w3.org/2000/svg',font=15;
function axis(lo,hi,{bounds=null,includeZero=false,integer=false,nonnegative=false,target=5}={}){
 if(!Number.isFinite(lo)||!Number.isFinite(hi)||lo>hi)throw Error('Invalid plot limits.');
 if(bounds){
  const [min,max]=bounds,step=(max-min)/5;
  return {min,max,step,ticks:Array.from({length:6},(_,i)=>min+i*step)};
 }
 if(includeZero){lo=Math.min(lo,0);hi=Math.max(hi,0);}
 if(lo===hi){
  const pad=integer?1:lo===0?.05:Math.abs(lo)*.01;
  lo-=pad;hi+=pad;
 }
 if(nonnegative)lo=Math.max(0,lo);
 const raw=Math.max((hi-lo)/target,Math.max(Math.abs(lo),Math.abs(hi))*Number.EPSILON*4,integer?1:0);
 const power=10**Math.floor(Math.log10(raw));
 let step=([1,2,2.5,5,10].find(n=>n*power>=raw*(1-1e-12)&&(!integer||Number.isInteger(n*power)))??10)*power;
 if(integer)step=Math.max(1,Math.round(step));
 const nearInteger=q=>Math.abs(q-Math.round(q))<1e-10?Math.round(q):q;
 const a=Math.floor(nearInteger(lo/step)),b=Math.max(a+1,Math.ceil(nearInteger(hi/step)));
 const min=a*step,max=b*step;
 return {min,max,step,ticks:Array.from({length:b-a+1},(_,i)=>(a+i)*step)};
}
function tick(v,a){
 const step=a.step;
 if(Math.abs(v)<step*1e-9)v=0;
 const e=Math.floor(Math.log10(step)), scaled=step/10**e;
 const digits=Math.max(0,-e+(Math.abs(scaled-2.5)<1e-8?1:0));
 // Scientific notation for genuinely tiny/large quantities, not arbitrary decimal tails.
 if(v!==0&&(Math.abs(v)>=1e10||Math.abs(v)<1e-4||digits>8)){
  const exp=Math.floor(Math.log10(Math.abs(v))),precision=Math.min(15,Math.max(0,exp-e+(Math.abs(scaled-2.5)<1e-8?1:0)));
  return v.toExponential(precision).replace(/(\.\d*?[1-9])0+e/,'$1e').replace(/\.0+e/,'e').replace('e+','e');
 }
 return v.toLocaleString('en-US',{minimumFractionDigits:digits,maximumFractionDigits:digits,useGrouping:true});
}
function unitBounds(unit){
 const u=String(unit??'').trim().toLowerCase();
 return ['%','at.%','wt.%','at%','wt%','percent','percentage'].includes(u)?[0,100]:['fraction','normalized fraction'].includes(u)?[0,1]:null;
}
function countAxis(label){return /attempt|iteration|evaluation|moves|sweep|timestep|step|count|\batoms\b/i.test(label);}
function labelWithUnit(label,unit){return unit&&!label.endsWith('('+unit+')')?label+' ('+unit+')':label;}
function node(tag,attrs={},value){
 const n=document.createElementNS(NS,tag);for(const [key,v] of Object.entries(attrs))n.setAttribute(key,v);if(value!=null)n.textContent=value;return n;
}
function text(x,y,label,anchor='middle',extra={}){
 return node('text',{x,y,'text-anchor':anchor,fill:'#536575',style:'font-family:system-ui,sans-serif;font-size:'+font+'px;fill:#536575',...extra},label);
}
const widthOf=s=>String(s).length*font*.66;
// Reserve a distinct band for the rotated y label, tick labels, and the x title.
function layout(xa,ya,yLabel,xLabel,{width=650,height=320}={}){
 const longestY=Math.max(...ya.ticks.map(v=>widthOf(tick(v,ya))));
 const longestX=Math.max(...xa.ticks.map(v=>widthOf(tick(v,xa))));
 const left=Math.ceil(48+longestY),rightPad=Math.ceil(Math.max(18,longestX/2+8));
 const W=Math.max(width,left+rightPad+Math.max(320,(xa.ticks.length-1)*(longestX+14),widthOf(xLabel)+12));
 const H=Math.max(height,Math.ceil(widthOf(yLabel)+92),ya.ticks.length*25+72),top=22,bottom=H-62,right=W-rightPad;
 return {W,H,left,right,top,bottom,px:x=>left+(x-xa.min)/(xa.max-xa.min)*(right-left),py:y=>bottom-(y-ya.min)/(ya.max-ya.min)*(bottom-top)};
}
function axes(s,xa,ya,g,{xLabel,yLabel,zero=false}){
 const {W,H,left,right,top,bottom,px,py}=g;
 for(const v of ya.ticks){const y=py(v);s.append(node('line',{x1:left,x2:right,y1:y,y2:y,stroke:'#e3e9ed','stroke-width':1}),text(left-9,y+5,tick(v,ya),'end'));}
 for(const v of xa.ticks){const x=px(v);s.append(node('line',{x1:x,x2:x,y1:bottom,y2:bottom+5,stroke:'#a8b6bf'}),text(x,bottom+23,tick(v,xa)));}
 s.append(node('path',{d:'M'+left+' '+top+'V'+bottom+'H'+right,stroke:'#a8b6bf',fill:'none'}),text((left+right)/2,H-12,xLabel),
  text(18,(top+bottom)/2,yLabel,'middle',{transform:'rotate(-90 18 '+((top+bottom)/2)+')'}));
 if(zero&&ya.min<=0&&ya.max>=0)s.append(node('line',{x1:left,x2:right,y1:py(0),y2:py(0),stroke:'#8798a4','stroke-width':2.5}));
}
root.SFPlotAxes={axis,tick,unitBounds,countAxis,labelWithUnit,layout,axes,text,widthOf};
})(typeof window!=='undefined'?window:globalThis);
