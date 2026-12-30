const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const A=require('../../src/ace'),MC=require('../../simulation/mc-controls'),C=require('../../src/compiler'),G=require('../../standard/geometry');
const model=G.generate({parent:'BCC',a:2.86,ratio:1,mode:'slab',plane:'100',nx:2,ny:2,nz:2,layers:4,frozen:0,vacuum:4,composition:{Fe:75,Co:25},reservoirSpecies:'O',seed:123});
const n=model.atoms.length,counts=Object.fromEntries(model.elements.map((e,i)=>[i+1,model.metadata.composition[e]])),bounds=Object.fromEntries(['x','y','z'].map((x,i)=>[x,[0,model.dims[i]]]));
const structure={n,t:3,counts,b:bounds,maxId:n};
const catalog={schema:'simsforge.adsorption-sites.v1',frame:'slab-normal-z',pbc:[true,true,false],host_atom_count:n,host_id_max:n,bounds:{lo:[0,0,0],hi:model.dims},host_reference:model.atoms.map((a,i)=>[i+1,...a.p]),sites:[{id:'a',position_A:[.1,.1,.1],occupancy:null,side:'upper',kind:'atop'},{id:'b',position_A:[.2,.2,.2],occupancy:null,side:'lower',kind:'atop'}]};
const header=process.env.SF_TEST_YACE?fs.readFileSync(process.env.SF_TEST_YACE,'utf8'):'elements: [Co, Fe, Mn, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n';
const setfl='one\ntwo\nthree\n4 Co Fe Mn O\n';
const base={attempts:1200,temperature_K:600,seed:42,swap_types:[1,2],active_types:[1,2],reference_type:2,delta_mu_eV:{1:.3,2:0},interstitial_type:3,mu_eV:-1,gc_move_fraction:.3,swap_move_fraction:.4};
test('all supported MC ensembles use site/host references, never zero oxygen population',()=>{
 for(const kind of Object.keys(MC.names)){
  const gc=MC.hasGC(kind),sub=MC.hasC(kind)||MC.hasSGC(kind);
  const s={...base,kind};const estimate=MC.sweepEstimate(s,structure,{catalog,metadata:model.metadata,reserved:gc?[3]:[]});
  assert.equal(estimate.value,1200/(gc?(sub?n+2:2):n),kind);
  if(gc)assert.match(estimate.label,/catalog sites/);
 }
 assert.deepEqual(MC.sweepEstimate({...base,kind:'fixed_site_gcmc'},structure),{value:1200/n,label:'initial atom population'});
 assert.equal(MC.sweepEstimate({...base,kind:'fixed_site_gcmc'},null),null);
});
function file(name,text){const f=new Blob([text]);f.name=name;return f;}
function payload(kind,style='pace',mapping=model.elements,data=model.data(),metadata=model.metadata){
 const name=style==='pace'?'FeO.yace':'FeCoO.eam.alloy',text=style==='pace'?header:setfl;
 const commands=style==='pace'?A.commands(name,text,mapping):A.eamCommands(style,[{name,text}],mapping);
 return {data:file('structure.data',data),metadata,mcSiteManifest:catalog,potentialFiles:[file(name,text)],design:{structure:{atom_style:'atomic',atom_count:n,boundary:['p','p','f'],atom_types:Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e}]))},potential:{manual:{pair_style:style,files:[name],atom_type_mapping:mapping},commands},protocol:[{...base,kind,tokens:[]}]}};
}
const load=name=>fs.readFileSync(path.join(__dirname,'../../src/templates',name),'utf8');
test('actual BCC slab exports Fe then Co, empty O; ACE and EAM compile exact maps and MC species',async()=>{
 assert.deepEqual(model.elements,['Fe','Co','O']);assert.deepEqual(model.metadata.atom_types,{1:'Fe',2:'Co',3:'O'});assert.equal(counts[3],0);
 for(const style of ['pace','eam/alloy','eam/fs'])for(const kind of ['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc']){
  const p=payload(kind,style),f=await C.compile(p,load),stage=JSON.parse(f['mc_plan.json']).stages[0];
  assert.match(f['potential.mod'],/pair_coeff \* \* potentials\/\S+ Fe Co O\n/);
  assert.equal(stage.interstitial_type,3);assert.equal(stage.element_by_type[3],'O');
  if(kind!=='fixed_site_gcmc')assert.deepEqual(stage.element_by_type,{1:'Fe',2:'Co',3:'O'});
 }
});
test('reordered structure, metadata-only labels, stale/swapped mappings and absent species',async()=>{
 const data=model.data().replace(/^1 (\S+) # Fe$/m,'2 $1 # Fe').replace(/^2 (\S+) # Co$/m,'1 $1 # Co').replace(/^(\d+) ([12]) ([-\d.]+ [-\d.]+ [-\d.]+)$/gm,(_,id,t,xyz)=>id+' '+(3-Number(t))+' '+xyz);
 const metadata={...model.metadata,atom_types:{1:'Co',2:'Fe',3:'O'}};
 assert.deepEqual(A.dataLabels(data,metadata),['Co','Fe','O']);
 assert.deepEqual(A.dataLabels(data.replace(/ # (Co|Fe|O)$/gm,''),metadata),['Co','Fe','O']);
 const f=await C.compile(payload('hybrid_sgc_gcmc','pace',['Co','Fe','O'],data,metadata),load);
 assert.match(f['potential.mod'],/Co Fe O\n/);assert.deepEqual(JSON.parse(f['mc_plan.json']).stages[0].element_by_type,{1:'Co',2:'Fe',3:'O'});
 for(const style of ['pace','eam/alloy'])await assert.rejects(C.compile(payload('hybrid_sgc_gcmc',style,['Co','Fe','O']),load),/structure/);
 await assert.rejects(C.compile(payload('fixed_site_gcmc','pace',['Fe','Co']),load),/mapping|type/);
 const p=payload('fixed_site_gcmc','eam/alloy');p.design.potential.commands=p.design.potential.commands.replace('Fe Co O','Co Fe O');await assert.rejects(C.compile(p,load),/commands/);
 assert.throws(()=>A.commands('FeO.yace',header,['Fe','Co','H']),/does not contain/);
 assert.throws(()=>A.dataLabels(model.data(),metadata),/conflicts/);
});
test('funcfl file position is checked against atomic number rather than filename',()=>{
 const files=[{name:'f1.eam',text:'comment\n27 58.933 3.5 FCC\n'},{name:'f2.eam',text:'comment\n26 55.845 2.86 BCC\n'}];
 assert.match(A.eamCommands('eam',files,['Co','Fe']),/pair_coeff 1 1 f1.eam/);
 assert.throws(()=>A.eamCommands('eam',files,['Fe','Co']),/atomic number/);
});
test('regenerated Fe-first slab keeps the legacy Fe reference and signed Co field through compilation',async()=>{
 const p=payload('hybrid_sgc_gcmc');
 const legacy={1:'Co',2:'Fe',3:'O'};
 p.design.protocol[0]=MC.speciesRebinding(legacy,model.metadata.atom_types).stage(p.design.protocol[0]);
 const files=await C.compile(p,load),stage=JSON.parse(files['mc_plan.json']).stages[0];
 assert.equal(stage.reference_type,1);assert.deepEqual(stage.delta_mu_eV,{1:0,2:.3});
 assert.deepEqual(stage.element_by_type,{1:'Fe',2:'Co',3:'O'});
 assert.equal(stage.interstitial_type,3);
});
