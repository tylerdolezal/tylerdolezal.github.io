/* Observable-specific correlated sampling, independent of display sampling.
   Geyer initial monotone positive sequence (reversible MC); batch means for general MD.
   All estimates are conditional on a stationary retained interval. */
(function(root){
'use strict';
const finite=Number.isFinite;
function moments(a){
 let mean=0,m2=0,n=0;for(const x of a){if(!finite(x))throw Error('Missing or nonfinite observation.');n++;const d=x-mean;mean+=d/n;m2+=d*(x-mean);}
 return {n,mean,sd:n>1?Math.sqrt(m2/(n-1)):null,variance:n>1?m2/(n-1):null};
}
function fft(re,im,inverse){
 const n=re.length;for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){[re[i],re[j]]=[re[j],re[i]];[im[i],im[j]]=[im[j],im[i]];}}
 for(let l=2;l<=n;l*=2){const t=(inverse?2:-2)*Math.PI/l,wr=Math.cos(t),wi=Math.sin(t);
  for(let i=0;i<n;i+=l){let u=1,v=0;for(let j=i;j<i+l/2;j++){const k=j+l/2,r=re[k]*u-im[k]*v,s=re[k]*v+im[k]*u;re[k]=re[j]-r;im[k]=im[j]-s;re[j]+=r;im[j]+=s;const a=u*wr-v*wi;v=u*wi+v*wr;u=a;}}}
 if(inverse)for(let i=0;i<n;i++)re[i]/=n;
}
function acf(a,mean){
 let n=1;while(n<2*a.length)n*=2;const re=new Float64Array(n),im=new Float64Array(n);
 for(let i=0;i<a.length;i++)re[i]=a[i]-mean;
 fft(re,im,false);for(let i=0;i<n;i++){re[i]=re[i]**2+im[i]**2;im[i]=0;}fft(re,im,true);
 const v=re[0],out=new Float64Array(a.length);for(let i=0;i<a.length;i++)out[i]=re[i]/v;return out;
}
function analyze(a,method='mc',{fullACF=false}={}){
 const m=moments(a),base={...m,method,ess:null,g:null,tau:null,mcse:null,acf:[],status:'insufficient',reason:''};
 if(m.n<32)return {...base,reason:'Fewer than 32 observations.'};
 if(!(m.variance>0))return {...base,status:'constant',reason:'No observed variation; mixing and uncertainty cannot be inferred.'};
 const rho=acf(a,m.mean);base.acf=Array.from(rho.subarray(0,Math.min(256,rho.length)));
 // Optional plotting data only; the legacy summary and estimator remain unchanged.
 if(fullACF)base.fullACF=rho;
 let g,cutoff=0,blocks=null;
 if(method==='md'){
  const b=Math.floor(Math.sqrt(m.n)),k=Math.floor(m.n/b);blocks=k;
  if(k<16)return {...base,reason:'Fewer than 16 complete batches.'};
  const means=[];for(let i=0;i<k;i++){let s=0;for(let j=0;j<b;j++)s+=a[i*b+j];means.push(s/b);}
  g=b*moments(means).variance/m.variance;cutoff=b;
 }else{
  let prev=Infinity,total=0;
  for(let i=0;i+1<rho.length;i+=2){const p=Math.min(prev,rho[i]+rho[i+1]);if(!(p>0))break;total+=p;prev=p;cutoff=i+1;}
  g=2*total-1;
 }
 if(!(finite(g)&&g>0))return {...base,reason:'Long-run variance estimate is nonpositive; no defensible ESS.'};
 const ess=m.n/g,mcse=Math.sqrt(m.variance*g/m.n);
 const reliable=ess>=50&&cutoff<m.n/4&&(method!=='md'||cutoff>=5*g);
 return {...base,g,tau:g/2,ess,mcse,cutoff,blocks,status:reliable?'estimated':'uncertain',reason:reliable?'Conditional estimate; stationarity is not established.':'Limited effective history or correlation window. Consider additional sampling if greater precision or stronger mixing evidence is needed.'};
}
function suggest(a,method='mc'){
 // Bounded advisory scan, no automatic change to the production window.
 // Do not thin: use every observation in each suffix.
 let best=null;for(let i=0;i<=8;i++){const start=Math.floor(a.length*i/16),r=analyze(a.subarray?a.subarray(start):a.slice(start),method);
  if(r.status==='estimated'&&(!best||r.ess>best.ess))best={start,ess:r.ess};}
 return best;
}
function invnorm(p){
 // Acklam rational approximation, sufficient for rank-normalized R-hat.
 const a=[-39.69683028665376,220.9460984245205,-275.9285104469687,138.357751867269,-30.66479806614716,2.506628277459239],b=[-54.47609879822406,161.5858368580409,-155.6989798598866,66.80131188771972,-13.28068155288572],c=[-.007784894002430293,-.3223964580411365,-2.400758277161838,-2.549732539343734,4.374664141464968,2.938163982698783],d=[.007784695709041462,.3224671290700398,2.445134137142996,3.754408661907416];
 const poly=(v,x)=>v.reduce((s,z)=>s*x+z,0);if(p<.02425){const q=Math.sqrt(-2*Math.log(p));return poly(c,q)/(poly(d,q)*q+1);}if(p>1-.02425)return -invnorm(1-p);const q=p-.5,r=q*q;return poly(a,r)*q/(poly(b,r)*r+1);
}
function rhat(chains){
 if(chains.length<2)return {value:null,reason:'Requires at least two compatible independent replicas.'};
 const n=Math.floor(Math.min(...chains.map(a=>a.length))/2);if(n<16)return {value:null,reason:'Fewer than 16 observations per split chain.'};
 // Equal-length trailing windows, split each into two halves.
 if(2*n*chains.length>500000)return {value:null,reason:"Rank-normalized agreement exceeds the 500,000-observation memory budget; no thinning was applied."};
 const splits=chains.flatMap(a=>[Array.from(a.slice(a.length-2*n,a.length-n)),Array.from(a.slice(a.length-n))]);
 const all=splits.flat(),sorted=all.slice().sort((a,b)=>a-b),mid=(sorted[Math.floor((sorted.length-1)/2)]+sorted[Math.floor(sorted.length/2)])/2;
 function rank(fold){
  const items=all.map((x,i)=>({x:fold?Math.abs(x-mid):x,i})).sort((a,b)=>a.x-b.x),z=new Float64Array(all.length);
  for(let i=0;i<items.length;){let j=i+1;while(j<items.length&&items[j].x===items[i].x)j++;const rank=(i+j+1)/2,v=invnorm((rank-.375)/(items.length+.25));for(let k=i;k<j;k++)z[items[k].i]=v;i=j;}
  const m=splits.map((_,i)=>moments(z.subarray(i*n,(i+1)*n))),w=m.reduce((s,x)=>s+x.variance,0)/m.length,b=n*moments(m.map(x=>x.mean)).variance;
  return w>0?Math.sqrt(((n-1)*w/n+b/n)/w):null;
 }
 const bulk=rank(false),folded=rank(true);
 return bulk===null?{value:null,reason:'No within-chain variation; replica agreement cannot be established.'}:{value:Math.max(bulk,folded??bulk),bulk,folded,splitLength:n,reason:'Rank-normalized folded split R-hat; values above 1.01 indicate possible disagreement.'};
}
function covariance(arrays){
 if(!arrays.length||arrays.some(a=>a.length!==arrays[0].length)||arrays[0].length<2)throw Error('Aligned populations required.');
 const m=arrays.map(moments),n=m[0].n;return arrays.map((a,i)=>arrays.map((b,j)=>{let s=0;for(let t=0;t<n;t++)s+=(a[t]-m[i].mean)*(b[t]-m[j].mean);return s/(n-1);}));
}
root.SFStatistics={analyze,suggest,rhat,covariance,moments};if(typeof module!=='undefined')module.exports=root.SFStatistics;
})(globalThis);

