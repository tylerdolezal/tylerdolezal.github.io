/* Shared browser validation for scoped PolyLab interstitial catalogs. */
(function(root){
'use strict';
const EPS=1e-7;
const near=(x,y)=>Number.isFinite(x)&&Math.abs(x-y)<=EPS;
function catalogError(m,metadata){
 const demanded=metadata?.polylab?.ignore_pbc_gb===true;
 if(!m)return demanded?'Select a central grain boundary catalog (Ignore PBC GB) for this host.':'';
 if(m.search?.ignore_pbc_gb!==true)
  return demanded?'This PolyLab project ignores the PBC grain boundary. Rescan with Ignore PBC GB enabled and use that catalog.':'';
 const lo=m.bounds?.lo?.[1],hi=m.bounds?.hi?.[1],planes=m.nominal_boundary_y_A,roles=m.nominal_boundary_roles,excluded=m.search.excluded_periodic_boundary_indices;
 const width=m.search.half_width_A;
 if(m.pbc?.[1]!==true||!(hi>lo)||!Array.isArray(planes)||planes.length!==2||!near(planes[0],lo)||!near(planes[1],(lo+hi)/2)||
    roles?.length!==2||roles[0]!=='periodic-seam'||roles[1]!=='central'||excluded?.length!==1||excluded[0]!==0||
    m.search.include_grain_interior!==false||!Number.isFinite(width)||width<=0)
  return 'Invalid central grain boundary catalog: expected central and periodic seam labels and a positive central search width.';
 if(!Array.isArray(m.sites)||m.sites.some(s=>{
  const y=s?.position_A?.[1],d=Math.abs(y-planes[1]);
  return !Number.isFinite(y)||s.region!=='grain-boundary'||s.nominal_boundary_index!==1||
   d>width+EPS||d>=Math.min(y-lo,hi-y);
 }))return 'A catalog marked Ignore PBC GB contains a site outside the central grain boundary region.';
 return '';
}
const api={catalogError};root.SimsForgeGBScope=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
