/* Integer-grid conventional-cell geometry for FCC and BCC. Directions are in
   cubic crystal indices; cell and site coordinates below are in units of a. */
(function(root){
'use strict';
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],norm=a=>Math.sqrt(dot(a,a)),mod=(x,n)=>((x%n)+n)%n,gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const primitive=v=>{let g=v.reduce(gcd,0);return v.map(x=>x/g)};
const normals={'110':[1,-1,0],'112':[1,1,-2],'123':[1,2,-3]};
function normal(family){if(!normals[family])throw Error('Unsupported BCC slip plane family.');return [...normals[family]];}
function frame(family,character){let y=normal(family),b=[1,1,1];return character==='edge'?[b,y,primitive(cross(b,y))]:[primitive(cross(y,b)),y,b]}
function translations(u,parent){return u.map(v=>v.map(x=>x*(parent==='BCC'?(v.every(x=>mod(x,2)===1)?1:2):(v.reduce((s,x)=>s+x,0)%2===0?1:2))))}
function enumerate(t,grid,include){
 let lengths=t.map(norm),basis=[],corners=Array.from({length:8},(_,i)=>[0,1,2].map(j=>t.reduce((s,v,k)=>s+((i>>k)&1)*v[j],0)));
 let lo=[0,1,2].map(j=>Math.min(...corners.map(v=>v[j]))),hi=[0,1,2].map(j=>Math.max(...corners.map(v=>v[j])));
 for(let i=lo[0];i<=hi[0];i++)for(let j=lo[1];j<=hi[1];j++)for(let k=lo[2];k<=hi[2];k++){
  let p=[i,j,k];if(!include(p))continue;
  let f=t.map(v=>dot(p,v)/dot(v,v));
  if(f.every(x=>x>=-1e-10&&x<1-1e-10))basis.push(f.map((x,i)=>Math.max(0,x)*lengths[i]/grid));
 }
 return basis;
}
function cell(u,parent){
 let t=translations(u,parent),basis=enumerate(t,2,p=>parent==='BCC'?p.every(x=>mod(x,2)===mod(p[0],2)):p.reduce((s,x)=>s+x,0)%2===0),expected=Math.abs(dot(t[0],cross(t[1],t[2])))/(parent==='BCC'?4:2);
 if(basis.length!==expected)throw Error('Internal unit cell count mismatch');
 return {basis,repeats:t.map(v=>norm(v)/2)};
}
function interstitialBasis(u,kind){
 if(!['oct','tet'].includes(kind))throw Error('Unknown BCC interstitial family');
 let t=translations(u,'BCC').map(v=>v.map(x=>2*x)),basis=enumerate(t,4,p=>{
  let r=p.map(x=>mod(x,4));
  if(kind==='oct')return r.every(x=>x===0||x===2)&&r.some(x=>x===0)&&r.some(x=>x===2);
  return r.includes(0)&&r.includes(2)&&r.some(x=>x===1||x===3);
 });
 let expected=Math.abs(dot(t[0],cross(t[1],t[2])))/64*(kind==='oct'?6:12);
 if(basis.length!==expected)throw Error('Internal BCC interstitial site count mismatch');
 return basis;
}
function* sites(m,kind){
 let basis=interstitialBasis(m.u,kind),[nx,ny,nz]=m.n,[dx,dy,dz]=m.repeat;
 for(let i=0;i<nx;i++)for(let j=0;j<ny;j++)for(let k=0;k<nz;k++)for(let b of basis)yield [i*dx+b[0]*m.a,j*dy+b[1]*m.a,k*dz+b[2]*m.a];
}
const api={normal,frame,cell,interstitialBasis,sites};root.DLCubic=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
