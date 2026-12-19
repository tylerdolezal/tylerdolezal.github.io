/* PolyLab pure-element prototype references. Lattice dimensions are starting
   values, not equilibrated values for any particular force field. See POLYLAB.md. */
(function(root){
'use strict';
const masses=Object.freeze({
  H:1.008,He:4.002602,Li:6.94,Be:9.0121831,B:10.81,C:12.011,N:14.007,O:15.999,F:18.998403163,Ne:20.1797,Na:22.98976928,Mg:24.305,
  Al:26.9815385,Si:28.085,P:30.973761998,S:32.06,Cl:35.45,Ar:39.948,K:39.0983,Ca:40.078,Sc:44.955908,Ti:47.867,V:50.9415,Cr:51.9961,
  Mn:54.938044,Fe:55.845,Co:58.933194,Ni:58.6934,Cu:63.546,Zn:65.38,Ga:69.723,Ge:72.63,As:74.921595,Se:78.971,Br:79.904,Kr:83.798,
  Rb:85.4678,Sr:87.62,Y:88.90584,Zr:91.224,Nb:92.90637,Mo:95.95,Tc:97.90721,Ru:101.07,Rh:102.9055,Pd:106.42,Ag:107.8682,Cd:112.414,
  In:114.818,Sn:118.71,Sb:121.76,Te:127.6,I:126.90447,Xe:131.293,Cs:132.90545196,Ba:137.327,La:138.90547,Ce:140.116,Pr:140.90766,Nd:144.242,
  Pm:144.91276,Sm:150.36,Eu:151.964,Gd:157.25,Tb:158.92535,Dy:162.5,Ho:164.93033,Er:167.259,Tm:168.93422,Yb:173.054,Lu:174.9668,Hf:178.49,
  Ta:180.94788,W:183.84,Re:186.207,Os:190.23,Ir:192.217,Pt:195.084,Au:196.966569,Hg:200.592,Tl:204.38,Pb:207.2,Bi:208.9804,Po:208.98243,
  At:209.98715,Rn:222.01758,Fr:223.01974,Ra:226.02541,Ac:227.02775,Th:232.0377,Pa:231.03588,U:238.02891,Np:237.04817,Pu:244.06421,Am:243.06138,Cm:247.07035,
  Bk:247.07031,Cf:251.07959,Es:252.083,Fm:257.09511,Md:258.09843,No:259.101,Lr:262.11,Rf:267.122,Db:268.126,Sg:271.134,Bh:270.133,Hs:269.1338,
  Mt:278.156,Ds:281.165,Rg:281.166,Cn:285.177,Nh:286.182,Fl:289.19,Mc:289.194,Lv:293.204,Ts:293.208,Og:294.214,
});
const defaults=Object.freeze({FCC:'Ni',BCC:'Fe',HCP:'Mg'});
const symbolsByNumber=Object.freeze(Object.keys(masses));
const ordinary={
  FCC: {"Al":[4.0495],"Ca":[5.58],"Ni":[3.524],"Cu":[3.615],"Sr":[6.08],"Rh":[3.8],"Pd":[3.89],"Ag":[4.09],"Yb":[5.49],"Ir":[3.84],"Pt":[3.92],"Au":[4.08],"Pb":[4.95],"Ac":[5.31],"Th":[5.08],"Es":[5.743]},
  BCC: {"Li":[3.49],"Na":[4.23],"K":[5.23],"V":[3.02],"Cr":[2.88],"Fe":[2.8553],"Rb":[5.59],"Nb":[3.3],"Mo":[3.15],"Cs":[6.05],"Ba":[5.02],"Eu":[4.61],"Ta":[3.31],"W":[3.16],"Ra":[5.148]},
  HCP: {"Be":[2.29,1.567],"Mg":[3.19599999702099,1.6230009042558153],"Sc":[3.31,1.594],"Ti":[2.95,1.588],"Co":[2.51,1.622],"Zn":[2.66,1.856],"Y":[3.65,1.571],"Zr":[3.23,1.593],"Tc":[2.74,1.604],"Ru":[2.7,1.584],"Cd":[2.98,1.886],"Gd":[3.64,1.588],"Tb":[3.6,1.581],"Dy":[3.59,1.573],"Ho":[3.58,1.57],"Er":[3.56,1.57],"Tm":[3.54,1.57],"Lu":[3.51,1.585],"Hf":[3.2,1.582],"Re":[2.76,1.615],"Os":[2.74,1.579],"Tl":[3.46,1.599]},
};
// Selected experimentally established alternatives. Cubic values marked as
// estimates are prototype scale choices, not phase-specific measurements.
const alternatives={
 FCC:{
  Fe:[3.65,'γ-Fe (austenite) · high temperature'],
  Co:[3.55,'FCC Co · high temperature'],
  La:[5.31,'β-La · high temperature; near-ambient La is DHCP'],
  Ce:[5.16,'γ-Ce · near ambient; FCC/DHCP depends on temperature and history'],
  Mn:[3.73,'γ-Mn · high temperature; ambient α-Mn is not the simple BCC prototype'],
 },
 BCC:{
  Be:[2.57,'β-Be · narrow high-temperature phase'],
  Ca:[4.44,'β-Ca · high temperature'],
  Sc:[3.69,'β-Sc · high temperature'],
  Ti:[3.31,'β-Ti · high temperature'],
  Mn:[2.96,'δ-Mn · high temperature; not ambient α-Mn'],
  Sr:[4.83,'β-Sr · high temperature'],
  Y:[4.08,'β-Y · high temperature'],
  Zr:[3.61,'β-Zr · high temperature'],
  La:[4.21,'γ-La · high temperature; near-ambient La is DHCP'],
  Ce:[4.10,'δ-Ce · high temperature'],
  Pr:[4.10,'β-Pr · high temperature; near-ambient Pr is DHCP'],
  Nd:[4.09,'β-Nd · high temperature; near-ambient Nd is DHCP'],
  Gd:[4.08,'β-Gd · high temperature'],
  Tb:[4.01,'β-Tb · high temperature'],
  Dy:[3.99,'β-Dy · high temperature'],
  Yb:[4.37,'γ-Yb · high temperature'],
  Hf:[3.61,'β-Hf · high temperature'],
  Tl:[3.86,'β-Tl · high temperature'],
  Th:[4.11,'β-Th · high temperature'],
 },
 HCP:{
  Fe:[2.47,'ε-Fe · high pressure',1.60],
  Yb:[3.88,'α-Yb · low temperature',1.62],
  Sm:[3.62,'β-Sm · high temperature',1.60],
 },
};
const byParent=Object.fromEntries(Object.keys(defaults).map(parent=>[parent,Object.freeze({
 ...Object.fromEntries(Object.entries(ordinary[parent]).map(([symbol,[a,cOverA]])=>[symbol,Object.freeze({
  parent,mass:masses[symbol],a,...(cOverA?{cOverA}:{}),kind:'ambient',note:'Near-ambient elemental phase (~1 bar); reference lattice dimensions are starting values.'
 })])),
 ...Object.fromEntries(Object.entries(alternatives[parent]).map(([symbol,[a,note,cOverA]])=>[symbol,Object.freeze({
  parent,mass:masses[symbol],a,...(cOverA?{cOverA}:{}),kind:'alternate',note:note+'. Approximate seed dimensions; use values for your conditions and potential.'
 })])),
})]));
function forParent(parent){return Object.hasOwn(byParent,parent)?byParent[parent]:Object.freeze({});}
function option(parent,symbol,allowCustom=false){
 const opts=forParent(parent);
 if(Object.hasOwn(opts,symbol))return opts[symbol];
 if(!allowCustom||!Object.hasOwn(defaults,parent)||!Object.hasOwn(masses,symbol))return null;
 return Object.freeze({parent,mass:masses[symbol],kind:'custom',note:'Custom geometry only. Enter lattice dimensions for your intended phase and conditions.'});
}
function availableLattices(symbol){return Object.keys(defaults).filter(parent=>option(parent,symbol));}
const api=Object.freeze({defaults,masses,symbolsByNumber,forParent,option,availableLattices});
root.PolyLabElements=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
