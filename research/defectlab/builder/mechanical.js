/* Geometry-only mechanical boundary preparation. No load or frozen constraint
   is applied by this module. All dimensions are in angstroms. */
(function(root){
'use strict';
const requireThat=(condition,message)=>{if(!condition)throw Error(message)};
const COLORS={0:'#9db8ce',1:'#7d9ed5',2:'#dfa061'};
function thickness(a,cutoff,automatic,manualPlanes,spacing=a/Math.sqrt(3)){
 requireThat(Number.isFinite(a)&&a>0&&(cutoff===null||Number.isFinite(cutoff)&&cutoff>0),'Enter a positive lattice parameter and, if supplied, positive cutoff.');
 const d=spacing;requireThat(Number.isFinite(d)&&d>0,"Invalid slip plane spacing.");const recommended=Math.ceil(Math.max(cutoff??0,4*d)/d-1e-9);
 const planes=automatic?recommended:manualPlanes;
 requireThat(Number.isSafeInteger(planes)&&planes>=1,'Grip thickness must be a positive whole number of planes.');
 return {d,recommended,planes,thickness:planes*d};
}
function proposeCore(x,L,clearance,a){
 requireThat(Number.isFinite(clearance)&&clearance>0&&clearance>=2*a,'Minimum x clearance must be at least two lattice parameters.');
 requireThat(2*clearance<L,'Cell is too short for the selected x-surface clearance. Increase x length or reduce the clearance.');
 // A small geometric margin allows for the outermost lattice plane and the
 // initial Volterra displacement. Actual displaced surface checks come later.
 const margin=Math.min(clearance+2*a,L/2);
 return Math.max(margin,Math.min(L-margin,x));
}
function prepare(m,records,options){
 const {automatic,manualPlanes,cutoff,minClearance}=options;
 requireThat(m.defect&&['edge','screw'].includes(m.defect.type),'Automatic shear grips require an inserted edge or screw dislocation.');
 requireThat(!m.pbc[1]&&m.pbc[2],'Automatic shear grips require nonperiodic y and periodic z.');
 const {d,recommended,planes,thickness:t}=thickness(m.a,cutoff,automatic,manualPlanes,m.defect.plane_spacing_A);
 const [Lx,Ly,Lz]=m.dims,layerCount=Math.round(Ly/d);
 requireThat(Math.abs(Ly/d-layerCount)<1e-6,'Cell y length does not contain complete slip-plane layers.');
 requireThat(2*planes<layerCount,'Grips would overlap or consume the entire mobile region. Increase y or reduce grip thickness.');
 const levels=m.parent==='HCP'?DLHCP.levels(m):null;
 const lowerCut=levels?(levels[planes-1]+levels[planes])/2:(planes-.5)*d,upperCut=levels?(levels[layerCount-planes-1]+levels[layerCount-planes])/2:(layerCount-planes-.5)*d;
 const groupFor=ref=>ref[1]<lowerCut?1:ref[1]>=upperCut?2:0;
 const refXmax=(m.n[0]-1)*m.repeat[0]+Math.max(...m.basis.map(p=>p[0]*m.a));
 const lower=[],upper=[];let lowerSum=0,upperSum=0,lowerInner=-Infinity,upperInner=Infinity,left=-Infinity,right=Infinity,id=0;
 let upperMin=Infinity,lowerMax=-Infinity;
 for(const r of records(m,false)){
   id++;const ref=r.ref||r.p,role=groupFor(ref);
   requireThat(r.p.every(Number.isFinite),'Non-finite atomic coordinate in mechanical configuration.');
   if(role===1){lower.push(id);lowerSum+=r.p[1];lowerInner=Math.max(lowerInner,r.p[1]);lowerMax=Math.max(lowerMax,ref[1]);}
   else if(role===2){upper.push(id);upperSum+=r.p[1];upperInner=Math.min(upperInner,r.p[1]);upperMin=Math.min(upperMin,ref[1]);}
   // Innermost envelope of the displaced original outermost x lattice planes.
   if(Math.abs(ref[0])<1e-6)left=Math.max(left,r.p[0]);
   if(Math.abs(ref[0]-refXmax)<1e-6)right=Math.min(right,r.p[0]);
 }
 requireThat(id===m.count,'Mechanical group atom count does not match the exported configuration.');
 requireThat(lower.length&&upper.length&&lower.length+upper.length<id,'Empty grip or mobile group. Enlarge the y dimension.');
 if(!m.pbc[0])requireThat(Number.isFinite(left)&&Number.isFinite(right)&&right>left,'Unable to identify the two x free surfaces.');
 const [cx,cy]=m.defect.core,leftClear=cx-left,rightClear=right-cx;
 if(!m.pbc[0])requireThat(Math.min(leftClear,rightClear)>=minClearance-1e-6,`Core is too near an x free surface (nearest ${(Math.min(leftClear,rightClear)/10).toFixed(2)} nm). Increase x length, center the core or reduce the clearance.`);
 const coreClear=Math.min(cy-lowerInner,upperInner-cy),requiredY=Math.max(2*m.a,cutoff??0);
 requireThat(coreClear>=requiredY-1e-6,`Core is too near a loading grip (${(coreClear/10).toFixed(2)} nm). Increase y height, move core toward mid-height or reduce grip thickness.`);
 const b=m.defect.burgers_simulation_A,sign=Math.sign(m.defect.type==='edge'?b[0]:b[2]);
 requireThat(sign===1||sign===-1,'Signed Burgers vector is invalid.');
 const warnings=[];
 if(planes<recommended)warnings.push('Manual grip is thinner than the provisional recommendation; check thickness convergence.');
 if(cutoff===null)warnings.push("Potential cutoff unknown; verify grip thickness after potential selection.");
 if(cutoff!==null&&upperInner-lowerInner<4*cutoff)warnings.push('Mobile height is less than four provisional cutoffs; boundary effects may dominate.');
 return {schema_version:1,enabled:true,mode:'boundary_driven_shear',normal_axis:'y',glide_axis:'x',line_axis:'z',frozen_end_caps:false,
   slip_plane_normal_simulation:[0,1,0],line_direction_simulation:[0,0,1],preferred_glide_direction_simulation:[1,0,0],
   burgers_vector_simulation_A:[...b],shear_component:m.defect.type==='edge'?'xy':'yz',shear_sign_for_positive_x:sign,traction_axis:m.defect.type==='edge'?'x':'z',
   plane_spacing_A:d,grip_planes:planes,recommended_grip_planes:recommended,grip_thickness_A:t,provisional_cutoff_A:cutoff,automatic_thickness:automatic,
   group_membership_basis:'undeformed reference coordinates; IDs in exported LAMMPS atom order',
   lower_group:'dl_lower',upper_group:'dl_upper',mobile_group:'dl_mobile',lower_atom_ids:lower,upper_atom_ids:upper,
   lower_atom_count:lower.length,upper_atom_count:upper.length,mobile_atom_count:id-lower.length-upper.length,
   reference_lower_cut_A:lowerCut,reference_upper_cut_A:upperCut,
   lower_reference_innermost_plane_A:lowerMax,upper_reference_innermost_plane_A:upperMin,
   lower_centroid_y_A:lowerSum/lower.length,upper_centroid_y_A:upperSum/upper.length,
   centroid_separation_A:upperSum/upper.length-lowerSum/lower.length,
   mobile_height_A:upperInner-lowerInner,core_to_grip_clearance_A:coreClear,min_core_to_grip_clearance_A:requiredY,
   nominal_face_area_A2:Lx*Lz,minimum_x_surface_clearance_A:m.pbc[0]?null:minClearance,core_to_x_surface_A:m.pbc[0]?null:{left:leftClear,right:rightClear},
   x_surface_envelope_A:m.pbc[0]?null:{left,right},warnings};
}
function classify(ref,mechanics){return !mechanics?0:ref[1]<mechanics.reference_lower_cut_A?1:ref[1]>=mechanics.reference_upper_cut_A?2:0}
const api={thickness,proposeCore,prepare,classify,COLORS};root.DLMechanical=api;if(typeof module!=='undefined')module.exports=api;
})(globalThis);
