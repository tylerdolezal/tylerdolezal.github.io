const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const S=require('../../src/species-order'),G=require('../../standard/geometry'),M=require('../../workspace/model'),P=require('../../polylab/export'),F=require('../../polylab/frame'),MC=require('../../simulation/mc-controls'),A=require('../../src/ace'),SGC=require('../../src/sgc-study');
const opts={parent:'BCC',a:2.866,ratio:1,nx:2,ny:2,nz:2,mode:'bulk',prototype:'',composition:{Fe:70,Co:20,Cr:10},seed:42};
const labels=(data,md)=>M.inspectData(data,md).types.map(t=>t.element);
test('native type ordering is deterministic, role based and deduplicates populated species shared across sublattices',()=>{
 assert.deepEqual(S.order({parent:'Fe',substitutional:['Cr','Co','Fe'],interstitial:['O','Cr','B','O'],reserved:['H','C']}),['Fe','Cr','Co','O','B','H','C']);
 assert.throws(()=>S.order({parent:'Fe',reserved:['Fe']}),/reserved empty/);
});
test('crystalLab preserves selected order, requested interstitial order and exact site type metadata',()=>{
 const c=G.generate({...opts,interstitials:{oct:{O:10,C:10},tet:{B:5,O:5}}});
 assert.deepEqual(c.elements,['Fe','Co','Cr','O','C','B']);
 assert.deepEqual(labels(c.data(),c.metadata),c.elements);
 const ids=c.metadata.atom_types;
 for(const [family,info] of Object.entries(c.metadata.interstitials.sublattices)){
  for(const [e,id] of Object.entries(info.species_type_ids)){assert.equal(ids[id],e);const range=info.atom_id_ranges[e];for(let i=range[0];i<=range[1];i++)assert.equal(c.atoms[i-1].element,e);}
 }
 const other=G.generate({...opts,hostElement:'Co',interstitials:{oct:{O:10,C:10},tet:{B:5,O:5}}});
 assert.deepEqual(other.elements,['Co','Fe','Cr','O','C','B']);
 assert.deepEqual(other.atoms,c.atoms); // no change in seeded assignments or coordinates
 assert.equal(other.metadata.parent_element,'Co');
 const b2=G.generate({...opts,prototype:'B2',species:['Fe','Co'],order:1});
 assert.deepEqual(labels(b2.data(),b2.metadata),['Fe','Co']);
 assert.equal(b2.metadata.parent_element,'Fe');
});
test('slabLab and polyLab produce the same Fe, Co, O type order including empty reservoir',()=>{
 const slab=G.generate({...opts,composition:{Fe:75,Co:25},mode:'slab',plane:'100',layers:4,vacuum:6,frozen:0,reservoirSpecies:'O'});
 const bicrystal=F.preset({...F.presetDefaults('BCC'),nx:1,ny:2,nz:1});
 const out=P.serialize(P.applyChemistry(bicrystal,'Fe',{alloy:{Co:25},interstitial:['O']},42),'Fe');
 for(const [data,md] of [[slab.data(),slab.metadata],[out.data,out.metadata]]){
  assert.deepEqual(labels(data,md),['Fe','Co','O']);assert.equal(md.composition.O,0);
  assert.deepEqual(md.atom_types,{1:'Fe',2:'Co',3:'O'});assert.equal(md.parent_element,'Fe');
  assert.deepEqual(A.dataLabels(data,md),['Fe','Co','O']);
 }
 const multi=P.serialize(P.applyChemistry(bicrystal,'Fe',{alloy:{Cr:10,Co:25},interstitial:['O','C']},42),'Fe');
 assert.deepEqual(labels(multi.data,multi.metadata),['Fe','Cr','Co','O','C']);
});
test('actual disloLab worker orders substitutional regions before interstitial regions; pristine state remains host only',async()=>{
 const replies=[],ctx=vm.createContext({File,Blob,console,self:{postMessage:r=>replies.push(r)}});
 const base=path.resolve(__dirname,'../../builder');
 ctx.importScripts=(...scripts)=>scripts.forEach(s=>vm.runInContext(fs.readFileSync(path.resolve(base,s.split('?')[0]),'utf8'),ctx));
 vm.runInContext(fs.readFileSync(path.join(base,'generation-worker.js'),'utf8'),ctx);
 const fields=Object.fromEntries(Object.entries({parentCrystal:'BCC',slipFamily:'110',element:'Fe',a:2.86,lx:1.2,ly:1.2,lz:1.2,ux:'1 0 0',uy:'0 1 0',uz:'0 0 1',point:'none',seed:42,which:'defect',cx:50}).map(([k,v])=>[k,{value:String(v)}]));for(const k of ['px','py','pz'])fields[k]={checked:true};
 ctx.self.onmessage({data:{action:'build',id:1,fields,composition:{Fe:75,Co:25},phases:[],chemRaw:'0 100 O oct 1 1 1\n0 100 Cr sub 10 10 2'}});
 assert.equal(replies.at(-1).error,undefined);
 for(const [which,expected] of [['defect',['Fe','Co','Cr','O']],['pristine',['Fe','Co']]]){
  for(const kind of ['json','data'])ctx.self.onmessage({data:{action:'export',id:2,kind,capture:true,which}});
  const [md,file]=replies.slice(-2).map(r=>{assert.equal(r.error,undefined);return r.result;});
  assert.deepEqual(labels(await file.text(),md),expected);assert.equal(md.parent_element,'Fe');
 }
});
test('legacy/uploaded numeric types are not reordered; regenerated protocol follows elements, including signed fields and GC',()=>{
 const before={1:{element:'Co'},2:{element:'Fe'},3:{element:'O'}},after={1:{element:'Fe'},2:{element:'Co'},3:{element:'O'}};
 const stage={kind:'hybrid_sgc_gcmc',active_types:[1,2],reference_type:2,delta_mu_eV:{1:0.87,2:0},interstitial_type:3,mu_eV:-1.1};
 const rebind=MC.speciesRebinding(before,after),s=rebind.stage(stage);
 assert.deepEqual(s.active_types,[2,1]);assert.equal(s.reference_type,1);assert.deepEqual(s.delta_mu_eV,{1:0,2:0.87});assert.equal(s.interstitial_type,3);assert.equal(s.mu_eV,-1.1);
 assert.deepEqual(stage.delta_mu_eV,{1:0.87,2:0});assert.equal(MC.speciesRebinding(before,before),null);
 const matrix={kind:'sgc_transmute',active_types:[1,2],reference_type:2,temperature_K:600,delta_mu_eV:{1:0.87,2:0},sgcStudy:{...SGC.defaults(),entry:'list',values:'0.8 0.9'}};
 assert.deepEqual(SGC.expand(rebind.stage(matrix)).map(x=>x.delta_mu_eV),[{1:0,2:0.8},{1:0,2:0.9}]);
 assert.deepEqual(rebind.study({intent:'csro',pair:[1,2]}),{intent:'csro',pair:[2,1]});
 const conflict=MC.speciesRebinding(before,{1:'Fe',2:'Fe',3:'O'}).stage(stage);
 assert.deepEqual(conflict.active_types,[]);assert.equal(conflict.reference_type,null);assert.deepEqual(conflict.delta_mu_eV,{});
 const missing=MC.speciesRebinding(before,{1:'Fe',2:'Co',3:'N'}).stage(stage);
 assert.equal(missing.interstitial_type,null);assert.equal(missing.mu_eV,null);
});
