/* Shared nominal material geometry, dimensions in Å, inputs in nm. */
function regionGeometry(s,dims){
 const [X,Y,Z]=dims, start=s.range[0], x=X*start/100;
 if(!Number.isFinite(start)||start<0||start>=100)throw Error('Invalid ordered region start.');
 let wx,wy,wz,axis=[1,0,0];
 if(s.shape==='ellipsoid'){
 const [A,B,D]=s.semi_axes_nm.map(v=>10*v),r=s.angle_deg*Math.PI/180,c=Math.cos(r),q=Math.sin(r);if(![A,B,D].every(v=>Number.isFinite(v)&&v>0)||!(s.angle_deg>=0&&s.angle_deg<=180))throw Error('Invalid ellipsoid dimensions.');wx=2*Math.hypot(A*c,B*q);wy=2*Math.hypot(A*q,B*c);wz=2*D;axis=[c,q,0];s.size_nm=[2*A/10,2*B/10,2*D/10];
 }else if(s.shape==='platelet'){
  const a=s.angle_deg*Math.PI/180,c=Math.cos(a),q=Math.sin(a),l=s.length_nm*10,t=s.thickness_nm*10;
  wz=s.z_thickness_nm==null?Z:s.z_thickness_nm*10;
  if(!(l>0&&t>0&&s.angle_deg>=0&&s.angle_deg<=180))throw Error('Invalid platelet dimensions.');
  wx=Math.abs(c)*l+Math.abs(q)*t;wy=Math.abs(q)*l+Math.abs(c)*t;axis=[c,q,0];
  s.size_nm=[l/10,t/10,wz/10];
 }else if(s.shape==='spheroid'){
  wx=wy=20*s.equatorial_radius_nm;wz=20*s.polar_radius_nm;s.size_nm=[wx/10,wy/10,wz/10];
 }else if(s.shape==='slab'){
  wx=X*(s.range[1]-start)/100;wy=Y;wz=Z;s.size_nm=[wx/10,Y/10,Z/10];
 }else throw Error('Unknown ordered morphology.');
 if(![wx,wy,wz].every(v=>Number.isFinite(v)&&v>0)||x+wx>X+1e-7||wy>Y+1e-7||wz>Z+1e-7)throw Error(s.shape+' exceeds material cell bounds.');
 s.center=[x+wx/2,Y/2,Z/2];s.range[1]=Math.min(100,start+100*wx/X);s.morphology_axis_sim=axis;return s;
}
function regionContains(s,p,dims){
 const x=p[0]/dims[0]*100;if(x<s.range[0]||x>=s.range[1])return false;
 if(s.shape==='slab')return true;
 const [dx,dy,dz]=p.map((v,i)=>v-s.center[i]);
 if(s.shape==='ellipsoid'){const [c,q]=s.morphology_axis_sim,[A,B,D]=s.semi_axes_nm.map(v=>10*v);return ((dx*c+dy*q)/A)**2+((-dx*q+dy*c)/B)**2+(dz/D)**2<=1+1e-12;}
 if(s.shape==='spheroid')return (dx/(10*s.equatorial_radius_nm))**2+(dy/(10*s.equatorial_radius_nm))**2+(dz/(10*s.polar_radius_nm))**2<=1+1e-12;
 const [c,q]=s.morphology_axis_sim;return Math.abs(dx*c+dy*q)<=5*s.length_nm&&Math.abs(-dx*q+dy*c)<=5*s.thickness_nm&&Math.abs(dz)<=5*s.size_nm[2]+1e-9;
}
