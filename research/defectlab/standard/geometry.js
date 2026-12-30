(function(root){
const Species=root.SFSpeciesOrder??(typeof module!=='undefined'?require('../src/species-order.js'):null);
const symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split(' ');
const weights=[1.008,4.0026,6.94,9.0122,10.81,12.011,14.007,15.999,18.998,20.180,22.990,24.305,26.982,28.085,30.974,32.06,35.45,39.948,39.098,40.078,44.956,47.867,50.942,51.996,54.938,55.845,58.933,58.6934,63.546,65.38,69.723,72.630,74.922,78.971,79.904,83.798,85.468,87.62,88.906,91.224,92.906,95.95,98,101.07,102.91,106.42,107.87,112.41,114.82,118.71,121.76,127.60,126.90,131.29,132.91,137.33,138.91,140.12,140.91,144.24,145,150.36,151.96,157.25,158.93,162.50,164.93,167.26,168.93,173.05,174.97,178.49,180.95,183.84,186.21,190.23,192.22,195.08,196.97,200.59,204.38,207.2,208.98,209,210,222,223,226,227,232.04,231.04,238.03,237,244,243,247,247,251,252,257,258,259,266,267,268,269,270,277,278,281,282,285,286,289,290,293,294,294];const masses=Object.fromEntries(symbols.map((e,i)=>[e,weights[i]]));
const fcc=[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]],bcc=[[0,0,0],[.5,.5,.5]],hcp=[[0,0,0],[.5,.5,0],[.5,1/6,.5],[0,2/3,.5]];
const prototypes={FCC:['L12','L10','D022'],BCC:['B2','D03','L21'],HCP:['D019']};
function unit(c){let {parent,prototype,a,ratio}=c;let d=[a,a,a],b=(parent==='FCC'?fcc:parent==='BCC'?bcc:hcp).map(p=>[...p,0]);if(parent==='HCP')d=[a,a*Math.sqrt(3),a*ratio];if(prototype==='L12')b=fcc.map((p,i)=>[...p,i===0?1:0]);if(prototype==='L10'){d[2]=a*ratio;b=fcc.map(p=>[...p,p[2]===0?0:1]);}if(prototype==='D022'){d[2]=2*a*ratio;b=[];for(let k=0;k<2;k++)for(let i=0;i<4;i++){let p=fcc[i];b.push([p[0],p[1],(p[2]+k)/2,i===(k?3:0)?1:0]);}}if(prototype==='B2')b=bcc.map((p,i)=>[...p,i]);if(['D03','L21'].includes(prototype)){d=[2*a,2*a,2*a];b=[];for(const p of fcc)for(let k=0;k<4;k++){let t=k/4;b.push([...p.map(v=>(v+t)%1),k===0?1:k===2?(prototype==='L21'?2:0):0]);}}if(prototype==='D019'){d=[2*a,2*a*Math.sqrt(3),a*ratio];b=[];for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<4;k++){let p=hcp[k];b.push([(p[0]+i)/2,(p[1]+j)/2,p[2],0]);}/* four B sites in 16-site rectangular supercell */for(let i=0;i<b.length;i++)b[i][3]=[0,3,12,15].includes(i)?1:0;}
return {d,b};}
// Surface presets are indexed in the parent lattice (Miller–Bravais for HCP).
const surfaces={
 FCC:[{id:'111',label:'(111)',hkl:[1,1,1]},{id:'110',label:'(110)',hkl:[1,1,0]},{id:'100',label:'(100)',hkl:[1,0,0]}],
 BCC:[{id:'110',label:'(110)',hkl:[1,1,0]},{id:'100',label:'(100)',hkl:[1,0,0]},{id:'112',label:'(112)',hkl:[1,1,2]},{id:'111',label:'(111)',hkl:[1,1,1]}],
 HCP:[{id:'0001',label:'(0001) · Basal',hkl:[0,0,0,1]},{id:'10-10',label:'(101̅0) · Prismatic I',hkl:[1,0,-1,0]},{id:'11-20',label:'(112̅0) · Prismatic II',hkl:[1,1,-2,0]},{id:'10-11',label:'(101̅1) · Pyramidal I',hkl:[1,0,-1,1]},{id:'11-22',label:'(112̅2) · Pyramidal II',hkl:[1,1,-2,2]},{id:'10-12',label:'(101̅2) · Extension twin plane',hkl:[1,0,-1,2]}]
};
const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);
const cross=(x,y)=>[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]];
const length=x=>Math.hypot(...x);
const norm=x=>x.map(v=>v/length(x));
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const primitive=x=>{let g=x.reduce((s,v)=>gcd(s,v),0);return x.map(v=>v/g)};
const modulo=(x,m)=>{let r=((x%m)+m)%m;return r<1e-8*m||m-r<1e-8*m?0:r};
function surfaceFrame(c,u=unit(c)){
 let preset=surfaces[c.parent].find(p=>p.id===c.plane);
 // Preserve saved cell-normal configurations from previous releases.
 if(!preset&&c.plane==='001')preset={id:'001',label:'Cell normal',hkl:c.parent==='HCP'?[0,0,0,1]:[0,0,1]};
 if(!preset)throw Error('Choose a supported surface orientation');
 let {d}=u;
 let [h,k,l]=preset.hkl;
 let m=c.parent==='HCP'?[h,h+2*k,preset.hkl[3]]:[h,k,l];
 // The rectangular HCP cell uses a1=(a,0), a2=(-a/2,sqrt(3)a/2).
 // Ordered cells may be integer supercells of these parent axes.
 const mult=c.prototype==='D019'?[2,2,1]:['D03','L21'].includes(c.prototype)?[2,2,2]:c.prototype==='D022'?[1,1,2]:[1,1,1];
 let indexed=m.map((v,i)=>v*mult[i]);
 m=primitive(indexed);
 const g=m.map((x,i)=>x/d[i]),z=norm(g),period=1/length(g);
 const [p,q,r]=m,s=c.parent==='HCP'?3:1;
 // Integer translations in the rectangular cell, not Cartesian Miller indices.
 let U,V;
 if(!p&&!q){U=[1,0,0];V=[0,1,0];}
 else {
  U=primitive([q,-p,0]);
  V=r?primitive([p*s*r,q*r,-(s*p*p+q*q)]):[0,0,1];
 }
 // Reduce each in-plane vector only when the fractional translation preserves
 // every site of the perfect chemically labelled basis (including sublattices).
 function compact(t){
  for(let f=u.b.length;f>=2;f--){
   if(u.b.length%f)continue;
   const v=t.map(a=>a/f);
   if(u.b.every(p=>u.b.some(q=>p[3]===q[3]&&[0,1,2].every(j=>{
    const diff=p[j]+v[j]-q[j];return Math.abs(diff-Math.round(diff))<1e-8;
   }))))return v;
  }
  return t;
 }
 U=compact(U);V=compact(V);
 const physical=t=>t.map((v,i)=>v*d[i]);
 let x=norm(physical(U)),y=norm(physical(V));
 if(dot(cross(x,y),z)<0){V=V.map(v=>-v);y=y.map(v=>-v);}
 const Lx=length(physical(U)),Ly=length(physical(V));
 if(Math.abs(dot(x,y))>1e-9||Math.abs(dot(x,z))>1e-9||Math.abs(dot(y,z))>1e-9)throw Error('Surface basis is not orthogonal');
 // Find the shortest integer translation to the next lattice-plane repeat.
 // gcd(m)=1 guarantees a vector W with m·W=1; the selected presets have small coefficients.
 let W=null,best=Infinity;
 const R=Math.max(4,...m.map(Math.abs))+1;
 for(let i=-R;i<=R;i++)for(let j=-R;j<=R;j++)for(let k=-R;k<=R;k++){
  const t=[i,j,k];if(dot(m,t)!==1)continue;let q=length(physical(t));if(q<best){best=q;W=t;}
 }
 if(!W)throw Error('Could not construct surface repeat');
 const w=physical(W),shift=[dot(w,x),dot(w,y)];
 const basis=[];
 // Select all original-cell sites in one orthogonal surface tile of height period.
 // Its lateral edges are exact lattice translations, but z repeats with a lateral shift.
 const corners=[];
 for(let i=0;i<8;i++)corners.push(d.map((di,j)=>((i&1?x[j]*Lx:0)+(i&2?y[j]*Ly:0)+(i&4?z[j]*period:0))/di));
 const lo=d.map((_,j)=>Math.floor(Math.min(...corners.map(v=>v[j])))-1);
 const hi=d.map((_,j)=>Math.ceil(Math.max(...corners.map(v=>v[j])))+1);
 const eps=1e-8;
 for(let i=lo[0];i<=hi[0];i++)for(let j=lo[1];j<=hi[1];j++)for(let k=lo[2];k<=hi[2];k++)for(const p of u.b){
  let v=physical([i+p[0],j+p[1],k+p[2]]),q=[dot(v,x),dot(v,y),dot(m,[i+p[0],j+p[1],k+p[2]])];
  if(q[0]/Lx>=-eps&&q[0]/Lx<1-eps&&q[1]/Ly>=-eps&&q[1]/Ly<1-eps&&q[2]>=-eps&&q[2]<1-eps)
   basis.push({x:modulo(q[0],Lx),y:modulo(q[1],Ly),phase:Math.round(q[2]*1e10)/1e10,site:p[3]});
 }
 const expected=Math.round(Lx*Ly*period/(d[0]*d[1]*d[2])*u.b.length);
 if(basis.length!==expected||!expected)throw Error('Incomplete surface tile');
 const phases=[...new Set(basis.map(p=>p.phase))].sort((a,b)=>a-b);
 const gaps=phases.map((v,i)=>(i===phases.length-1?1+phases[0]-v:phases[i+1]-v)*period);
 return {preset,normal:z,rotation:[x,y,z],translations:[U,V],cellTranslations:[physical(U),physical(V)],Lx,Ly,period,shift,basis,phases,gaps,indexed,d_hkl:1/length(indexed.map((v,i)=>v/d[i]))};
}
function buildSurface(c,u){
 if(!Number.isInteger(c.layers)||c.layers<4||c.layers>100||!Number.isInteger(c.frozen)||c.frozen<0||c.frozen>=c.layers||!Number.isFinite(c.vacuum)||c.vacuum<0)throw Error('Invalid slab settings');
 const f=surfaceFrame(c,u),{phases,gaps,period}=f,P=phases.length;
 const groups=phases.map(v=>f.basis.filter(p=>p.phase===v));
 const count=Array.from({length:c.layers},(_,i)=>groups[i%P].length).reduce((s,v)=>s+v,0)*c.nx*c.ny;
 if(count>1000000)throw Error('Configuration exceeds one million atoms');
 const last=c.layers-1,span=(Math.floor(last/P)+phases[last%P]-phases[0])*period;
 // Add half the minimum interlayer spacing as a boundary margin on either side.
 // Vacuum is additional to this margin (including when vacuum=0).
 const margin=Math.min(...gaps)/2+c.vacuum;
 const dims=[f.Lx*c.nx,f.Ly*c.ny,span+2*margin],atoms=[];
 for(let layer=0;layer<c.layers;layer++){
  const repeat=Math.floor(layer/P),z=(repeat+phases[layer%P]-phases[0])*period+margin;
  for(const p of groups[layer%P]){
   const x=modulo(p.x+repeat*f.shift[0],f.Lx),y=modulo(p.y+repeat*f.shift[1],f.Ly);
   for(let j=0;j<c.ny;j++)for(let i=0;i<c.nx;i++)atoms.push({p:[x+i*f.Lx,y+j*f.Ly,z],site:p.site,fixed:layer<c.frozen});
  }
 }
 const metadata={surface_family:f.preset.id,surface_indices:f.preset.hkl,surface_index_convention:c.parent==='HCP'?'Miller-Bravais parent':'Miller parent',surface_normal:f.normal,rotation:f.rotation,
  in_plane_translations:f.cellTranslations,atomic_layers:c.layers,frozen_layers:c.frozen,atomic_span:span,atomic_layer_gaps:gaps,interplanar_spacing:f.d_hkl,normal_repeat:period,vacuum_per_side:c.vacuum,surface_padding_per_side:margin};
 if(gaps.every(g=>Math.abs(g-gaps[0])<1e-8))metadata.plane_spacing=gaps[0];
 return {atoms,dims,metadata};
}
function generate(c){
 if(!['FCC','BCC','HCP'].includes(c.parent)||!Number.isFinite(c.a)||!(c.a>0)||!Number.isFinite(c.ratio)||!(c.ratio>0)||!['bulk','slab'].includes(c.mode)||![c.nx,c.ny,c.nz].every(x=>Number.isInteger(x)&&x>0&&x<=200))throw Error('Invalid lattice or repetitions');
 if(c.prototype&&!prototypes[c.parent].includes(c.prototype))throw Error('Unsupported prototype');
 const u=unit(c),{d,b}=u;let atoms=[],dims,metadata={};
 if(c.mode==='slab'&&c.parent==='FCC'&&!c.prototype&&c.plane!=='001'){
  // Preserve the smaller FCC tiles and the same physical dimensions as earlier versions.
  let old=legacy.generate({...c,element:'Ni'});atoms=old.atoms;dims=old.dims;metadata={...old.metadata,surface_indices:surfaces.FCC.find(p=>p.id===c.plane).hkl,surface_index_convention:'Miller parent',surface_normal:old.metadata.rotation[2],atomic_span:(c.layers-1)*old.spacing,atomic_layer_gaps:[old.spacing],surface_padding_per_side:c.vacuum+old.spacing/2,interplanar_spacing:c.a/length(surfaces.FCC.find(p=>p.id===c.plane).hkl)};
 }else if(c.mode==='slab')({atoms,dims,metadata}=buildSurface(c,u));
 else{
  if(b.length*c.nx*c.ny*c.nz>1000000)throw Error('Configuration exceeds one million atoms');
  for(let k=0;k<c.nz;k++)for(let j=0;j<c.ny;j++)for(let i=0;i<c.nx;i++)for(const p of b)atoms.push({p:[(i+p[0])*d[0],(j+p[1])*d[1],(k+p[2])*d[2]],site:p[3],fixed:false});
  dims=[c.nx*d[0],c.ny*d[1],c.nz*d[2]];
 }
let n=atoms.length,seed=c.seed>>>0;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;}if(c.prototype){let k=c.prototype==='L21'?3:2;if(!Array.isArray(c.species)||c.species.length!==k||c.species.some(e=>!masses[e])||new Set(c.species).size!==k)throw Error('Select '+k+' distinct elements for the sublattices');let eta=c.order??1;if(!Number.isFinite(eta)||eta<0||eta>1)throw Error('Invalid degree of order');let groups=Array.from({length:k},()=>[]);for(let atom of atoms){groups[atom.site].push(atom);atom.element=c.species[atom.site];}let sizes=groups.map(g=>g.length);let shuffle=a=>{for(let i=a.length-1;i>0;i--){let j=Math.floor(rnd()*(i+1));[a[i],a[j]]=[a[j],a[i]];}};let offset=Array(k).fill(0);groups.forEach(shuffle);for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){let count=Math.min(sizes[i]-offset[i],sizes[j]-offset[j],Math.round((1-eta)*sizes[i]*sizes[j]/n));for(let t=0;t<count;t++){groups[i][offset[i]++].element=c.species[j];groups[j][offset[j]++].element=c.species[i];}}let baseline=sizes.reduce((s,v)=>s+(v/n)**2,0),correct=atoms.filter(a=>a.element===c.species[a.site]).length/n;metadata.requested_order=eta;metadata.realized_order=baseline<1?(correct-baseline)/(1-baseline):1;metadata.sublattice_species=c.species;metadata.sublattice_counts=sizes;metadata.occupancy_counts=groups.map(g=>c.species.map(e=>g.filter(a=>a.element===e).length));}else{if(Object.values(c.composition).some(v=>!Number.isFinite(v)||v<0||v>100))throw Error('Each composition must be 0–100 at%');let entries=Object.entries(c.composition).filter(([e,v])=>v>0);if(entries.some(([e,v])=>!masses[e]||!Number.isFinite(v))||Math.abs(entries.reduce((s,[e,v])=>s+v,0)-100)>1e-6)throw Error('Composition must sum to 100 at%');let counts=entries.map(([e,v])=>({e,n:Math.floor(n*v/100),r:n*v/100%1}));let left=n-counts.reduce((s,x)=>s+x.n,0);counts.sort((a,b)=>b.r-a.r);for(let i=0;i<left;i++)counts[i].n++;let labels=counts.flatMap(x=>Array(x.n).fill(x.e));for(let i=n-1;i>0;i--){let j=Math.floor(rnd()*(i+1));[labels[i],labels[j]]=[labels[j],labels[i]];}atoms.forEach((x,i)=>x.element=labels[i]);}
// Preserve the population and seeded placement algorithm. Only numeric type IDs
// follow the user's chemical selection order, not alphabetical order.
const hostPresent=new Set();for(const atom of atoms)hostPresent.add(atom.element);
const requestedHost=c.prototype?c.species:Object.keys(c.composition);
const hostOrder=requestedHost.filter(e=>hostPresent.has(e));
const parentElement=hostOrder.includes(c.hostElement)?c.hostElement:hostOrder[0];
let interstitialSites=null;
if(c.mode==='bulk'&&c.interstitials){
 const I=root.SFCrystalInterstitials??(typeof module!=='undefined'?require('./interstitials.js'):null);
 if(!I)throw Error('Interstitial geometry unavailable. Reload crystalLab.');
 if(Object.values(c.interstitials).some(v=>Object.keys(v).length)){
  const result=I.decorate(c,u,atoms,masses);metadata.interstitials=result.metadata;interstitialSites=result.sites;n=atoms.length;
 }else interstitialSites=I.describe(c,u);
}
const interstitialPresent=new Set();for(const atom of atoms)if(atom.interstitial)interstitialPresent.add(atom.element);
const interstitialOrder=[...new Set(['oct','tet'].flatMap(f=>Object.keys(c.interstitials?.[f]??{})))].filter(e=>interstitialPresent.has(e));
const reserved=c.mode==='slab'&&c.reservoirSpecies?[c.reservoirSpecies]:[];
if(reserved.some(e=>!masses[e]))throw Error('Choose a valid insertion species.');
const elements=Species.order({parent:parentElement,substitutional:hostOrder,interstitial:interstitialOrder,reserved});
const counts=Object.fromEntries(elements.map(e=>[e,0]));atoms.forEach(x=>counts[x.element]++);
if(metadata.interstitials)for(const family of Object.values(metadata.interstitials.sublattices))family.species_type_ids=Object.fromEntries(Object.entries(family.species_counts).filter(([,n])=>n>0).map(([e])=>[e,elements.indexOf(e)+1]));
if(reserved.length)metadata.reserved_insertion_species=reserved[0];
metadata={...metadata,version:'0.11.4',geometry:c.mode,count:n,pbc:[true,true,c.mode==='bulk'],lattice_parameter:c.a,parent:c.parent,prototype:c.prototype||null,ratio:c.ratio,seed:c.seed,composition:counts,atom_types:Species.atomTypes(elements),parent_element:parentElement,species_ordering:Species.policy,requested_composition:c.prototype?null:c.composition,reference_bounds:{lo:[0,0,0],hi:dims},units:'angstrom',defect_inserted:!!metadata.interstitials&&n>metadata.interstitials.host_atom_count,frozen_atom_ids:atoms.flatMap((x,i)=>x.fixed?[i+1]:[])};delete metadata.element;const data=()=>`CrystalLab ${c.parent} ${c.prototype||'random'}\n\n${n} atoms\n${elements.length} atom types\n\n${dims.map((v,i)=>`0 ${v.toFixed(10)} ${'xyz'[i]}lo ${'xyz'[i]}hi`).join('\n')}\n\nMasses\n\n${elements.map((e,i)=>`${i+1} ${masses[e]} # ${e}`).join('\n')}\n\nAtoms # atomic\n\n${atoms.map((x,i)=>`${i+1} ${elements.indexOf(x.element)+1} ${x.p.map(v=>v.toFixed(10)).join(' ')}`).join('\n')}\n`;return {atoms,dims,metadata,data,elements,interstitialSites};}
const legacy=root.DLGeometry;root.DLGeometry={generate,masses,symbols,prototypes,unit,surfaces,surfaceFrame};if(typeof module!=='undefined')module.exports=root.DLGeometry;
})(globalThis);
