/* Shared accessible tables, downloadable vector plots, and CSV. */
(function(root){
'use strict';
const NS='http://www.w3.org/2000/svg';
const colors=['#267477','#ac6b35','#7668a2','#3c6597','#936072','#677957'];
function node(tag,text,parent){const n=document.createElement(tag);if(text!=null)n.textContent=text;if(parent)parent.append(n);return n;}
function svgNode(tag,attrs={},text){const n=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(text!=null)n.textContent=text;return n;}
function download(name,data,type){const url=URL.createObjectURL(new Blob([data],{type})),a=node('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);}
function button(parent,label,fn){const b=node('button',label,parent);b.type='button';b.className='button secondary';b.onclick=fn;return b;}
function csv(rows){return rows.map(r=>r.map(x=>'"'+String(x??'').replaceAll('"','""')+'"').join(',')).join('\n')+'\n';}
function table(parent,headers,rows,label){const wrap=node('div',null,parent);wrap.className='batch-table';wrap.tabIndex=0;wrap.setAttribute('role','region');wrap.setAttribute('aria-label',label||headers.join(', '));const t=node('table',null,wrap),th=node('thead',null,t),tr=node('tr',null,th);for(const h of headers)node('th',h,tr).scope='col';const body=node('tbody',null,t);for(const r of rows){const tr=node('tr',null,body);for(const [i,c] of r.entries())node(i===0?'th':'td',c,tr);}return wrap;}
const fmt=(v,n=7)=>Number.isFinite(v)?Number(v.toPrecision(n)).toString():'—';
function plot(parent,{title,yLabel,xLabel='Elapsed stage time (ps)',series,categories=null,zero=false,filename='plot.svg'}){
 const A=root.SFPlotAxes, pts=series.flatMap(s=>s.points).filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y));if(!pts.length)return;
 let lo=Infinity,hi=-Infinity,xlo=Infinity,xhi=-Infinity;for(const p of pts){lo=Math.min(lo,p.y);hi=Math.max(hi,p.y);xlo=Math.min(xlo,p.x);xhi=Math.max(xhi,p.x);}
 const ya=A.axis(lo,hi,{includeZero:zero}),xa=categories?{min:-.6,max:categories.length-.4,ticks:[],step:1}:A.axis(xlo,xhi,{nonnegative:true});
 const g=A.layout(xa.ticks.length?xa:{...xa,ticks:[0]},ya,yLabel,xLabel,{width:categories?Math.max(650,150*categories.length):720,height:320}); 
 const legendRows=series.length>1?Math.ceil(series.length/2):0;
 const H=g.H+(categories?64:0)+legendRows*24, svg=svgNode('svg',{xmlns:NS,viewBox:'0 0 '+g.W+' '+H,role:'img','aria-label':title,style:'width:100%;min-width:'+(categories?Math.max(440,110*categories.length):440)+'px;background:white'});
 const fig=node('figure',null,parent);fig.className='sf-result-plot';const header=node('div',null,fig);header.className='sf-result-plot-head';node('figcaption',title,header);const wrap=node('div',null,fig);wrap.style.overflowX='auto';wrap.append(svg);
 A.axes(svg,xa,ya,g,{xLabel:categories?'':xLabel,yLabel,zero});
 if(categories){
  for(const [i,c] of categories.entries()){
   const x=g.px(i),words=String(c).split(/\s+/),lines=[];let line='';for(const w of words){if(line&&(line+' '+w).length>18){lines.push(line);line=w;}else line+=(line?' ':'')+w;}if(line)lines.push(line);
   for(const [j,l] of lines.slice(0,3).entries())svg.append(A.text(x,g.bottom+20+j*17,l.length>24?l.slice(0,22)+'…':l,'middle',{style:'font-family:system-ui,sans-serif;font-size:12px;fill:#536575'}));
  }
  svg.append(A.text((g.left+g.right)/2,H-12,xLabel));
 }
 for(const [i,s] of series.entries()){
  const color=s.color||colors[i%colors.length],full=s.points.filter(p=>Number.isFinite(p.y));
  if(categories){for(const p of full){const x=g.px(p.x),y=g.py(p.y),base=g.py(0);const bar=svgNode('rect',{x:x-22,y:Math.min(y,base),width:44,height:Math.max(1,Math.abs(base-y)),rx:2,fill:color});bar.append(svgNode('title',{},categories[p.x]+': '+p.y+' '+yLabel));svg.append(bar);}}
  else {
   const stride=Math.max(1,Math.ceil(full.length/700)),sample=[];
   for(let j=0;j<full.length;j+=stride){let a=j,b=j,e=Math.min(j+stride,full.length);for(let k=j+1;k<e;k++){if(full[k].y<full[a].y)a=k;if(full[k].y>full[b].y)b=k;}for(const k of [...new Set([j,a,b,e-1])].sort((a,b)=>a-b))sample.push(full[k]);}
   svg.append(svgNode('polyline',{points:sample.map(p=>g.px(p.x).toFixed(2)+','+g.py(p.y).toFixed(2)).join(' '),fill:'none',stroke:color,'stroke-width':1.8,'stroke-linejoin':'round',...(s.dashed?{'stroke-dasharray':'6 4'}:{})}));
   if(sample.length===1)svg.append(svgNode('circle',{cx:g.px(sample[0].x),cy:g.py(sample[0].y),r:4,fill:color}));
  }
 }
 if(series.length>1){for(const [i,s] of series.entries()){const x=g.left+(i%2)*(g.right-g.left)/2,y=g.H+(categories?64:0)+16+Math.floor(i/2)*24,color=s.color||colors[i%colors.length];svg.append(svgNode('line',{x1:x,x2:x+20,y1:y-4,y2:y-4,stroke:color,'stroke-width':2,...(s.dashed?{'stroke-dasharray':'6 4'}:{})}),A.text(x+26,y,s.name,'start',{style:'font-family:system-ui,sans-serif;font-size:12px;fill:#536575'}));}}
 button(header,'Save SVG',()=>download(filename,new XMLSerializer().serializeToString(svg),'image/svg+xml'));
 return fig;
}
root.SFScientificView={node,download,button,csv,table,fmt,plot,colors};
})(globalThis);
