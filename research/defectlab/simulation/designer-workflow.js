/* Presentation and conservative pair expansion for the existing simulation model. */
((root)=>{
'use strict';
const groups={
 minimize:{title:'Minimize',glyph:'M12 3v15m-6-6 6 6 6-6M4 21h16',kinds:['minimization']},
 mc:{title:'MC',glyph:'M3 7h14m-4-4 4 4-4 4M21 17H7m4-4-4 4 4 4',kinds:['canonical_swap','sgc_transmute','fixed_site_gcmc','hybrid_sgc_gcmc','hybrid_c_gcmc','hybrid_c_sgc','hybrid_c_sgc_gcmc']},
 md:{title:'MD',glyph:'M2 13h4l3-7 5 12 4-8h4',kinds:['equilibration','dynamics','annealing','relaxation','loading']},
 hybrid:{title:'MC/MD',glyph:'M6 8a7 7 0 0 1 12-2l2 2m-5 0h5V3M18 16a7 7 0 0 1-12 2l-2-2m5 0H4v5',kinds:[]},
 neb:{title:'NEB',glyph:'M3 17c4 0 5-9 9-9s5 9 9 9M3 17h.01M12 8h.01M21 17h.01',kinds:['neb']}
};
const setupLabels={hybrid_c_sgc:"Canonical + semi-grand",hybrid_c_sgc_gcmc:"Canonical + semi-grand + fixed-site GC",canonical_swap:'Canonical · swap identities',sgc_transmute:'Semi-grand · transmute species',fixed_site_gcmc:'Grand canonical · fixed-site insertion/deletion',hybrid_sgc_gcmc:'Semi-grand + fixed-site GC',equilibration:'Thermal equilibration',dynamics:'Molecular dynamics',annealing:'Thermal annealing',relaxation:'Post-loading relaxation',loading:'Mechanical loading',minimization:'Energy minimization',neb:'Climbing-image NEB'};
function icon(path){
 const ns='http://www.w3.org/2000/svg',s=document.createElementNS(ns,'svg'),p=document.createElementNS(ns,'path');
 s.setAttribute('viewBox','0 0 24 24');s.setAttribute('aria-hidden','true');
 for(const [k,v] of Object.entries({d:path,fill:'none',stroke:'currentColor','stroke-width':'1.8','stroke-linecap':'round','stroke-linejoin':'round'}))p.setAttribute(k,v);
 s.append(p);return s;
}
function nextSeed(max,used){
 for(let n=492845;n<=max;n++)if(!used.has(n)){used.add(n);return n;}
 throw Error('No unused seed is available.');
}
root.SFStageWorkflow={groups,setupLabels,icon,nextSeed};
})(globalThis);
