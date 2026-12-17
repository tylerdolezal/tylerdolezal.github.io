/* Orthogonal HCP repeat cells, reference X=[2 -1 -1 0], Y=[0 1 -1 0], Z=[0001]. */
(function(root){
const X=[1,0,0],Y=[0,1,0],Z=[0,0,1],neg=v=>v.map(x=>-x);
function frame(f,p){if(f==='0001')return p==='screw'?[Y,Z,X]:[X,Z,neg(Y)];if(f==='10-10')return p==='screw'?[neg(Z),Y,X]:[X,Y,Z];throw Error('Unsupported HCP slip family');}
function indices(u){return u.map(v=>[2*v[0],-v[0]+v[1],-v[0]-v[1],v[2]]);}
function cell(u,ca){if(!Number.isFinite(ca)||ca<=0)throw Error('c/a must be positive');let L=[1,Math.sqrt(3),ca],base=[[0,0,0],[.5,.5,0],[.5,1/6,.5],[0,2/3,.5]],axes=u.map(v=>v.findIndex(x=>x!==0)),repeats=axes.map(i=>L[i]);let basis=base.map(p=>axes.map((i,j)=>((u[j][i]*p[i]%1+1)%1)*L[i]));return {basis,repeats};}
function spacing(f,a,ca){return f==='0001'?a*ca/2:a*Math.sqrt(3)/4;}
function levels(m){let base=[...new Set(m.basis.map(p=>Math.round(p[1]*1e10)/1e10))].sort((a,b)=>a-b);return Array.from({length:m.n[1]},(_,j)=>base.map(y=>j*m.repeat[1]+y*m.a)).flat();}
function coreY(m,y){let l=levels(m),g=l.slice(1).map((v,i)=>(v+l[i])/2);return g.reduce((a,b)=>Math.abs(b-y)<Math.abs(a-y)?b:a);}
root.DLHCP={frame,indices,cell,spacing,levels,coreY};if(typeof module!=='undefined')module.exports=root.DLHCP;
})(globalThis);
