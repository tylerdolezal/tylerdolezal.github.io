/* Geometry-only interstitial route seeds for an actual orthogonal host. */
(function(root){
'use strict';
const EPS=1e-9,MAX_ATOMS=250000,MAX_GRID=65000,MAX_SEEDS=2200,MAX_SITES=360,MAX_PATHS=80;
const dims=['x','y','z'];
const shell=[];
for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++)for(let k=-1;k<=1;k++)if(i||j||k)shell.push([i,j,k]);
const mod=(v,L)=>((v%L)+L)%L;
const sq=v=>v.reduce((s,x)=>s+x*x,0);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const norm=v=>Math.sqrt(sq(v));
const between=(x,l,h)=>x>=l-EPS&&x<=h+EPS;
const vector=x=>Array.isArray(x)&&x.length===3&&x.every(Number.isFinite);
const str=x=>x.join(',');
const cmp=(a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2];
function normalize(model,options){
  const lo=model?.bounds?.lo,hi=model?.bounds?.hi,md=model?.metadata||{},pbc=model?.pbc??md.pbc;
  const a=model?.latticeParameter??md.lattice_parameter??md.a;
  if(!vector(lo)||!vector(hi)||lo.some((v,i)=>hi[i]<=v)||!Array.isArray(pbc)||pbc.length!==3||
    !pbc.every(v=>typeof v==='boolean')||!Number.isFinite(a)||a<.05||a>100)
    throw Error('Local diffusion paths require an orthogonal host box, periodic flags and a positive lattice parameter.');
  if(!Array.isArray(model.atoms)||model.atoms.length<4||model.atoms.length>MAX_ATOMS)
    throw Error('Local diffusion paths require 4 to '+MAX_ATOMS.toLocaleString('en-US')+' host atoms.');
  const L=hi.map((x,i)=>x-lo[i]);
  if(L.some((v,i)=>!Number.isFinite(v)||(pbc[i]&&v<.45*a)))throw Error('Invalid box or a periodic dimension too short for an interstitial path preview.');
  const dmin=[Infinity,Infinity,Infinity], dmax=[-Infinity,-Infinity,-Infinity];
  const periodic=(v,i)=>pbc[i]?lo[i]+mod(v-lo[i],L[i]):v;
  const wrap=p=>p.map(periodic);
  const delta=(p,q)=>p.map((v,i)=>{const d=v-q[i];return pbc[i]?d-L[i]*Math.round(d/L[i]):d;});
  const atoms=model.atoms.map((atom,i)=>{
    const r=dims.map(k=>atom[k]);
    if(!r.every((v,j)=>Number.isFinite(v)&&between(v,lo[j],hi[j])))
      throw Error('Host atom '+(atom.id??i+1)+' is outside its declared orthogonal box.');
    const p=wrap(r);
    for(let j=0;j<3;j++){dmin[j]=Math.min(dmin[j],p[j]);dmax[j]=Math.max(dmax[j],p[j]);}
    return p;
  });
  const opt=(key,def,min,max)=>{
    const x=options[key]??def;
    if(!Number.isFinite(x)||x<min||x>max)throw Error(key+' must be in '+min+'–'+max+'.');
    return x;
  };
  const maxPaths=opt('maxPaths',30,1,MAX_PATHS);
  if(!Number.isInteger(maxPaths))throw Error('maxPaths must be an integer.');
  const pol=md.polylab||{};
  const rawWidth=pol.ignore_pbc_gb===true?pol.void_search_half_width_A:undefined;
  if(rawWidth!==undefined&&(!Number.isFinite(rawWidth)||rawWidth<=0))
    throw Error('The recorded polyLab grain boundary search width must be positive.');
  const zoneRadius=rawWidth??opt('zoneRadius_A',1.35*a,.35*a,12*a);
  const surfaceMargin=opt('surfaceMargin_A',.9*a,.35*a,5*a);
  const gridSpacing=opt('gridSpacing_A',.22*a,.12*a,.45*a);
  const siteClearance=opt('siteClearance_A',.31*a,.15*a,.8*a);
  const minClearance=opt('minClearance_A',.25*a,.12*a,.8*a);
  const minHop=opt('minHop_A',.32*a,.1*a,2*a);
  const maxHop=opt('maxHop_A',.96*a,.2*a,2.5*a);
  if(maxHop<=minHop)throw Error('maxHop_A must exceed minHop_A.');
  const cfg={maxPaths,zoneRadius,surfaceMargin,gridSpacing,siteClearance,minClearance,minHop,maxHop};
  const guard=(p,x=surfaceMargin)=>p.every((v,i)=>pbc[i]||between(v,dmin[i]+x,dmax[i]-x));
  const warnings=['Geometric path seeds only. Void maxima and clearances do not establish relaxed sites, equivalent orientations, barriers or diffusivity.'];
  const center=options.center_A;
  let region,axisMarks,zone,directionAxis,centralScope;
  if(pol.ignore_pbc_gb===true){
    const planes=pol.boundary_positions_A;
    if(pol.boundary_normal_lab!=='y'||!pbc[1]||!Array.isArray(planes)||planes.length!==2||
       !Number.isFinite(planes[0])||Math.abs(planes[0]-lo[1])>1e-7||
       !Number.isFinite(planes[1])||planes[1]<=lo[1]+EPS||planes[1]>=hi[1]-EPS)
      throw Error('Central-only paths require verified polyLab central/seam planes in the periodic y cell. Transfer the matching host and metadata again.');
    const central=planes[1], ymin=Math.max(central-zoneRadius,(lo[1]+central)/2+EPS),
      ymax=Math.min(central+zoneRadius,(hi[1]+central)/2-EPS);
    centralScope={mode:'central-only',axis:'y',central_A:central,seam_A:lo[1],y_range_A:[ymin,ymax]};
    region='grain-boundary';directionAxis=1;axisMarks=[[],[central],[]];
    zone=p=>Math.abs(p[1]-central);
    warnings.push('Central grain boundary only: y-seam candidates and hops are excluded from diffusion seeds. The host remains periodic in y; this does not constrain NEB relaxation.');
  }else if(center!==undefined){
    if(!vector(center)||!center.every((x,i)=>between(x,lo[i],hi[i])))throw Error('center_A must be an [x,y,z] point inside the host box.');
    region='user-region';axisMarks=center.map(x=>[x]);zone=p=>norm(delta(p,center));
  }else if(model.source==='poly'||md.polylab){
    const axis=dims.indexOf(pol.boundary_normal_lab);
    const planes=model.boundaryPositions??pol.boundary_positions_A;
    if(axis>=0&&Array.isArray(planes)&&planes.length&&planes.every(p=>Number.isFinite(p)&&between(p,lo[axis],hi[axis]))){
      region='grain-boundary';directionAxis=axis;axisMarks=dims.map((_,i)=>i===axis?planes:[]);
      zone=p=>Math.min(...planes.map(x=>Math.abs(delta(p,p.map((v,i)=>i===axis?x:v))[axis])));
      warnings.push('Region uses the nominal polyLab interface plane(s) in the current host coordinates; verify any migrated boundary before using these paths.');
    }
  }
  if(!region&&(model.source==='dislo'||md.defect)){
    const def=md.defect||{},dir=def.line,c=def.core;
    // In disloLab exports def.core=[x,y] and def.line=[0,0,1]. Do not
    // extrapolate an arbitrary oblique line through wrapped images.
    if(Array.isArray(dir)&&dir.length===3&&dir[0]===0&&dir[1]===0&&Math.abs(dir[2])===1&&
        Array.isArray(c)&&c.length>=2&&c.slice(0,2).every((v,i)=>Number.isFinite(v)&&between(v,lo[i],hi[i]))){
      region='dislocation-core';directionAxis=2;axisMarks=[[c[0]],[c[1]],[]];
      zone=p=>{const [dx,dy]=delta(p,[c[0],c[1],p[2]]);return Math.hypot(dx,dy);};
      warnings.push('Region uses the nominal straight z-axis disloLab core; the real core may move after relaxation.');
    }
  }
  if(!region){
    const c=lo.map((v,i)=>(v+hi[i])/2);
    region='central-region';axisMarks=c.map(v=>[v]);zone=p=>norm(delta(p,c));
    warnings.push('No recognized interface or straight dislocation core metadata. Searching around the box center, not an identified defect; set center_A to override.');
  }
  const centralPoint=p=>!centralScope||between(p[1],...centralScope.y_range_A);
  function chordInZone(start,step){
    if(centralScope)return centralPoint(start)&&centralPoint(start.map((v,i)=>v+step[i]));
    // The minimum-image squared distance is convex on each interval between
    // changes to the nearest plane or reference image. Its maximum is thus
    // attained at the ends of one of these intervals.
    const cuts=[0,1];
    for(let i=0;i<3;i++){
      const dx=step[i], marks=axisMarks[i];
      if(!dx||!marks.length) continue;
      const s=start[i],t=s+dx, left=Math.min(s,t),right=Math.max(s,t), images=[];
      for(const mark of marks){
        if(!pbc[i]){images.push(mark);continue;}
        for(let j=Math.floor((left-mark)/L[i])-1;j<=Math.ceil((right-mark)/L[i])+1;j++){
          images.push(mark+j*L[i]);
        }
      }
      images.sort((u,v)=>u-v);
      for(let j=0;j<images.length-1;j++){
        const q=(images[j]+images[j+1])/2;
        if(q>left&&q<right) cuts.push((q-s)/dx);
      }
    }
    return cuts.every(t=>zone(start.map((x,i)=>x+t*step[i]))<=cfg.zoneRadius+EPS);
  }
  return {lo,hi,L,pbc,a,atoms,dmin,dmax,wrap,delta,guard,cfg,region,axisMarks,zone,chordInZone,directionAxis,warnings,centralScope,centralPoint};
}
function atomIndex(m){
  const n=m.L.map(L=>Math.max(1,Math.floor(L/(.74*m.a))));
  const pitch=m.L.map((L,i)=>L/n[i]),cells=new Map();
  function index(v,i){return Math.floor((v-m.lo[i])/pitch[i]);}
  for(const p of m.atoms){
    const key=str(p.map((x,i)=>Math.min(n[i]-1,Math.max(0,index(x,i)))));
    if(!cells.has(key))cells.set(key,[]);
    cells.get(key).push(p);
  }
  function nearby(x,r,fn){
    const axes=x.map((v,i)=>{
      let j0=index(v-r,i),j1=index(v+r,i);
      if(!m.pbc[i]){
        j0=Math.max(j0,0);j1=Math.min(j1,n[i]-1);
        return Array.from({length:Math.max(0,j1-j0+1)},(_,q)=>j0+q);
      }
      return Array.from({length:Math.min(n[i],j1-j0+1)},(_,q)=>mod(j0+q,n[i]));
    });
    for(const i of axes[0])for(const j of axes[1])for(const k of axes[2]){
      const items=cells.get(str([i,j,k]));
      if(items)for(const p of items)fn(p);
    }
  }
  function point2(p){
    const r=1.35*m.a;
    let best=r*r;
    nearby(p,r,q=>{const d=sq(m.delta(q,p));if(d<best)best=d;});
    return best<r*r?best:NaN;
  }
  function segment2(a,b,cap2){
    const d=b.map((x,i)=>x-a[i]), d2=sq(d), half=d.map(x=>x/2);
    const mid=half.map((x,i)=>x+a[i]);
    let best=cap2;
    const r=Math.sqrt(cap2)+Math.sqrt(d2)/2+EPS;
    nearby(mid,r,p=>{
      const v=m.delta(p,mid);
      // Enumerate all periodic atom images that could beat the current
      // distance. Radius in each dimension uses segment's half extent.
      const cand=v.map((x,i)=>{
        if(!m.pbc[i])return [x];
        const h=Math.abs(half[i])+Math.sqrt(best)+EPS, L=m.L[i];
        const j0=Math.ceil((-h-x)/L),j1=Math.floor((h-x)/L);
        return Array.from({length:Math.max(0,j1-j0+1)},(_,k)=>x+(k+j0)*L);
      });
      for(const x of cand[0])for(const y of cand[1])for(const z of cand[2]){
        const u=[x+half[0],y+half[1],z+half[2]], s=Math.max(0,Math.min(1,dot(u,d)/d2));
        const dd=sq(u.map((f,i)=>f-s*d[i]));
        if(dd<best)best=dd;
      }
    });
    return best;
  }
  return {point2,segment2};
}
function buildSites(m,index){
  const {cfg}=m;
  if(m.pbc.some((isP,i)=>!isP&&m.dmax[i]-m.dmin[i]<2*cfg.surfaceMargin+cfg.gridSpacing))
    return {sites:[],samples:0,warning:'The material is too thin for the requested free-surface guard; enlarge the model or reduce the guard.'};
  let scans;
  for(let s=cfg.gridSpacing;s<=cfg.gridSpacing*2.5;s*=1.2){
    const pad=4*s;
    const from=m.lo.map((v,i)=>m.pbc[i]?v:Math.max(v,m.dmin[i]+cfg.surfaceMargin-pad));
    const to=m.hi.map((v,i)=>m.pbc[i]?v:Math.min(v,m.dmax[i]-cfg.surfaceMargin+pad));
    const n=from.map((x,i)=>Math.max(3,Math.ceil((to[i]-x)/s)));
    if(n.some(v=>v>250000))return {sites:[],samples:0,warning:'The specimen dimensions exceed the local grid safety limit; use a smaller host.'};
    const step=from.map((x,i)=>(to[i]-x)/n[i]);
    const coords=from.map((x,i)=>Array.from({length:n[i]},(_,j)=>x+(j+.5)*step[i]));
    const active=coords.map((vs,i)=>vs.flatMap((v,j)=>{
      const marks=m.axisMarks[i];
      const near=m.centralScope&&i===1?between(v,m.centralScope.y_range_A[0]-pad,m.centralScope.y_range_A[1]+pad):marks.some(x=>{
        let d=v-x;if(m.pbc[i])d-=m.L[i]*Math.round(d/m.L[i]);return Math.abs(d)<=cfg.zoneRadius+pad;
      });
      return !marks.length||near?[j]:[];
    }));
    const total=active.reduce((p,c)=>p*c.length,1);
    if(total<=MAX_GRID){scans={coords,active,n,step,s,pad};break;}
  }
  if(!scans)return {sites:[],samples:0,warning:'Search grid exceeds '+MAX_GRID.toLocaleString('en-US')+' points. Narrow the zone or increase grid spacing.'};
  const {coords,active,n,step,s,pad}=scans;
  const field=new Map(), location=q=>q.map((v,i)=>coords[i][v]);
  const wrapIndex=q=>q.map((v,i)=>m.pbc[i]?mod(v,n[i]):v);
  for(const i of active[0])for(const j of active[1])for(const k of active[2]){
    const ix=[i,j,k], p=location(ix);
    if(m.zone(p)<=cfg.zoneRadius+pad)field.set(str(ix),index.point2(p));
  }
  const threshold=cfg.siteClearance**2, seeds=[];
  for(const i of active[0])for(const j of active[1])for(const k of active[2]){
    const ix=[i,j,k], v=field.get(str(ix));
    if(!Number.isFinite(v)||v<threshold*.72)continue;
    const p=location(ix);
    if(m.zone(p)>cfg.zoneRadius+2*s||!m.guard(p,cfg.surfaceMargin-s))continue;
    const local=shell.every(d=>{
      const q=wrapIndex(ix.map((f,t)=>f+d[t])),w=field.get(str(q));
      return Number.isFinite(w)&&w<=v+1e-8*m.a*m.a;
    });
    if(local)seeds.push({p,v});
  }
  seeds.sort((a,b)=>b.v-a.v||cmp(a.p,b.p));
  const found=[], merge=.20*m.a, refineR=1.6*Math.max(...step);
  for(const seed of seeds.slice(0,MAX_SEEDS)){
    let {p,v}=seed;
    for(let h=Math.max(...step)/2;h>=.005*m.a;h/=2){
      for(let lap=0;lap<5;lap++){
        let target=null,best=v;
        for(const d of shell){
          const q=m.wrap(p.map((x,i)=>x+h*d[i]));
          if(!m.guard(q,cfg.surfaceMargin-s)||m.zone(q)>cfg.zoneRadius+s||sq(m.delta(seed.p,q))>refineR**2)continue;
          const w=index.point2(q);
          if(w>best+EPS){best=w;target=q;}
        }
        if(!target)break;p=target;v=best;
      }
    }
    if(v<threshold||!m.guard(p)||!m.centralPoint(p)||m.zone(p)>cfg.zoneRadius)continue;
    if(shell.some(d=>{
      const q=m.wrap(p.map((x,i)=>x+.012*m.a*d[i]));
      return index.point2(q)>v+.0007*m.a*m.a;
    }))continue;
    if(found.some(site=>sq(m.delta(p,site.p))<merge**2))continue;
    found.push({p,v});
    if(found.length>=MAX_SITES)break;
  }
  const hints=[];
  if(s>cfg.gridSpacing*(1+EPS))hints.push('The local grid was coarsened to fit the preview safety limit.');
  if(seeds.length>MAX_SEEDS||found.length===MAX_SITES)hints.push('The preview capped the candidate void list; it is not exhaustive.');
  return {sites:found,samples:field.size,warning:hints.join(' ')};
}
function paths(model,options={}){
  if(!options||typeof options!=='object'||Array.isArray(options))throw Error('Supply local path options as an object.');
  if(options.mechanism!==undefined&&options.mechanism!=='interstitial')throw Error('Local path preview currently supports only interstitial diffusion.');
  const m=normalize(model,options), idx=atomIndex(m),grid=buildSites(m,idx),paths=[];
  if(grid.warning)m.warnings.push(grid.warning);
  const sites=grid.sites, pool=[];
  for(let i=0;i<sites.length;i++)for(let j=i+1;j<sites.length;j++){
    const start=sites[i],end=sites[j], d=m.delta(end.p,start.p), dist=norm(d);
    if(dist<m.cfg.minHop||dist>m.cfg.maxHop)continue;
    const unwrapped=start.p.map((x,k)=>x+d[k]);
    // All free axes form a convex guard. For interpreted local zones, screen
    // the chord itself so a shortcut does not leave the requested region.
    if(!m.chordInZone(start.p,d))continue;
    const clear=Math.sqrt(idx.segment2(start.p,unwrapped,Math.min(start.v,end.v)));
    if(clear+EPS<m.cfg.minClearance)continue;
    pool.push({start,end,unwrapped,dist,clear});
  }
  pool.sort((a,b)=>b.clear-a.clear||a.dist-b.dist||cmp(a.start.p,b.start.p)||cmp(a.end.p,b.end.p));
  for(const [i,p] of pool.slice(0,m.cfg.maxPaths).entries()){
    const d=p.unwrapped.map((v,k)=>v-p.start.p[k]);
    const refAngle=m.directionAxis===undefined?undefined:Math.acos(Math.min(1,Math.abs(d[m.directionAxis]/p.dist)))*180/Math.PI;
    paths.push({id:'L'+String(i+1).padStart(3,'0'),family:'void-to-void',region:m.region,mechanism:'interstitial',
      start_A:p.start.p.slice(),end_A:p.end.p.slice(),waypoints_A:[p.start.p.slice(),p.unwrapped],
      clearance_A:p.clear,min_clearance_A:p.clear,distance_A:p.dist,hop_length_A:p.dist,
      endpoint_clearances_A:[Math.sqrt(p.start.v),Math.sqrt(p.end.v)],
      enters_periodic_image:p.unwrapped.some((x,k)=>m.pbc[k]&&Math.abs(x-p.end.p[k])>EPS),
      ...(m.region==='grain-boundary'?{angle_to_interface_normal_deg:refAngle}:{}),
      ...(m.centralScope?{grain_boundary_scope:structuredClone(m.centralScope)}:{}),
      ...(m.region==='dislocation-core'?{angle_to_dislocation_line_deg:refAngle}:{}),
      method:'straight minimum-image chord between two geometry-only void maxima'});
  }
  if(!paths.length&&m.centralScope)m.warnings.push('No central grain boundary hop met the screens. Revisit the box or search band in polyLab; no periodic seam paths were substituted.');
  else if(!paths.length)m.warnings.push(sites.length<2?
    'Fewer than two eligible local voids were found. Try a larger region, different center, finer grid, or a better-relaxed structure.':
    'Local voids were found, but no direct route passed the length, region and host-clearance screens. No path was invented; try another region or inspect the structure.');
  if(pool.length>paths.length)m.warnings.push('Showing '+paths.length+' ranked routes out of '+pool.length+' eligible pairs.');
  return {mode:'local-interstitial',paths,warnings:m.warnings,region:m.region,
    site_count:sites.length,grid_samples:grid.samples,eligible_pair_count:pool.length};
}
const api=Object.freeze({paths});
root.DiffusionLocal=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
