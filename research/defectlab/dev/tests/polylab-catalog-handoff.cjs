const {test}=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const F=require('../../polylab/frame'),P=require('../../polylab/export'),V=require('../../polylab/interstitial'),MC=require('../../simulation/mc-controls'),C=require('../../src/compiler'),A=require('../../src/ace');
const model=P.applyChemistry(F.preset({...F.presetDefaults('BCC'),nx:1,ny:2,nz:1}),'Fe',{alloy:{Co:25},interstitial:['O']},42);
const manifest=V.scan({...model,hostElement:'Fe'},{halfWidth:2.86,spacing:.7,ignorePbcGb:true});
const options={ignorePbcGb:true,voidSearchHalfWidthA:2.86,mcSiteManifest:manifest};
const load=name=>fs.readFileSync(path.join(__dirname,'../../src/templates',name),'utf8');
const data=P.serialize(model,'Fe',options);
const structure={n:model.atoms.length,t:3,maxId:model.atoms.length,counts:{1:data.metadata.composition.Fe,2:data.metadata.composition.Co,3:0},b:Object.fromEntries(['x','y','z'].map((x,i)=>[x,[model.bounds.lo[i],model.bounds.hi[i]]]))};
test('real PolyLab scan transfers complete central GB manifest and matching native host',async()=>{
 const before=Object.fromEntries(['DLStore','location','localStorage','confirm'].map(k=>[k,globalThis[k]]));let saved;
 try{
  globalThis.DLStore={get:async()=>saved,put:async p=>{saved=structuredClone(p)}};
  globalThis.location={href:'https://example.test/research/defectlab/polylab/index.html',search:''};
  globalThis.localStorage={setItem(){}};
  globalThis.confirm=()=>true;
  assert.equal(await P.continueToDesigner(model,'Fe',options),true);
  assert.match(location.href,/simulation\/index.html$/);
  assert.deepEqual(saved.mcSiteManifest,manifest);
  assert.equal(await saved.data.text(),data.data);
  assert.deepEqual(saved.metadata.atom_types,{1:'Fe',2:'Co',3:'O'});
  assert.equal(saved.metadata.composition.O,0);
  assert.ok(manifest.sites.length>0);
  const restored=MC.restoredCatalog(saved,structure,data.metadata);
  assert.deepEqual(restored,{manifest,name:'polylab-interstitial-sites.json',error:''});
  assert.equal(MC.sweepEstimate({kind:'fixed_site_gcmc',attempts:1000},structure,{catalog:restored.manifest,metadata:data.metadata}).value,1000/manifest.sites.length);
 }finally{for(const [k,v] of Object.entries(before))if(v===undefined)delete globalThis[k];else globalThis[k]=v;}
});
test('restore prioritizes new geometry and explicit clears and preserves legacy storage',()=>{
 const old={mcSiteManifest:manifest,mcSiteManifestName:'old.json'};
 assert.equal(MC.restoredCatalog({...old,draftDesign:{mcSiteManifest:null}},structure,data.metadata).manifest,null);
 assert.equal(MC.restoredCatalog({...old,geometryChanged:true,draftDesign:{mcSiteManifest:null}},structure,data.metadata).manifest,manifest);
 assert.equal(MC.restoredCatalog({draftDesign:old},structure,data.metadata).manifest,manifest);
 assert.equal(MC.restoredCatalog(old,structure,data.metadata).name,'old.json');
 assert.match(MC.restoredCatalog(old,{...structure,n:structure.n+1},data.metadata).error,/host atom count/);
 assert.match(MC.restoredCatalog({...old,mcSiteManifest:{...manifest,sites:[]}},structure,data.metadata).error,/unoccupied/);
});
test('actual catalog compiles with Fe Co O mapping, site coordinates and IDs; mismatched host rejected',async()=>{
 const header=process.env.SF_TEST_YACE?fs.readFileSync(process.env.SF_TEST_YACE,'utf8'):'elements: [Co, Fe, Mn, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n';
 const potential=new File([header],'FeO.yace'),mapping=['Fe','Co','O'];
 const p={data:new File([data.data],'structure.data'),metadata:data.metadata,mcSiteManifest:manifest,potentialFiles:[potential],design:{structure:{atom_style:'atomic',atom_count:structure.n,boundary:['p','p','p'],atom_types:Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e}]))},potential:{manual:{pair_style:'pace',files:['FeO.yace'],atom_type_mapping:mapping},commands:A.commands('FeO.yace',header,mapping)},protocol:[{kind:'hybrid_sgc_gcmc',attempts:1000,temperature_K:600,seed:42,active_types:[1,2],reference_type:1,delta_mu_eV:{1:0,2:.3},interstitial_type:3,mu_eV:-1,gc_move_fraction:.3,tokens:[]}]}};
 const files=await C.compile(p,load);
 const out=JSON.parse(files['mc_sites.json']);
 assert.deepEqual(out.sites,manifest.sites);assert.deepEqual(out.host_reference,manifest.host_reference);assert.equal(out.search.ignore_pbc_gb,true);
 const stage=JSON.parse(files['mc_plan.json']).stages[0];
 assert.equal(stage.interstitial_type,3);assert.equal(stage.ignore_pbc_gb,true);assert.deepEqual(stage.element_by_type,{1:'Fe',2:'Co',3:'O'});
 assert.match(files['potential.mod'],/FeO.yace Fe Co O/);
 const wrong=structuredClone(manifest);wrong.host_reference[0][1]+=.1;
 await assert.rejects(C.compile({...p,mcSiteManifest:wrong},load),/host positions/);
});
test('GC preview compiles a concentration-derived Fe/O reservoir and shared CG settings',async()=>{
 const header='elements: [Co, Fe, Mn, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n';
 const mapping=['Fe','Co','O'],potential=new File([header],'FeO.yace');
 const stage={kind:'fixed_site_gcmc',attempts:100,temperature_K:600,seed:42,interstitial_type:3,gc_sampling:'relaxation-assisted',gc_reservoir:{mode:'bulk_concentration',unit:'ppm',concentration:100,site_family:'oct'},tokens:[]};
 const p={data:new File([data.data],'structure.data'),metadata:data.metadata,mcSiteManifest:manifest,potentialFiles:[potential],design:{structure:{atom_style:'atomic',atom_count:structure.n,boundary:['p','p','p'],atom_types:Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e}]))},potential:{manual:{pair_style:'pace',files:['FeO.yace'],atom_type_mapping:mapping},commands:A.commands('FeO.yace',header,mapping)},protocol:[stage]}};
 const files=await C.compile(p,load),spec=JSON.parse(files['mc_plan.json']).stages[0];
 assert.equal(spec.gc_sampling,'relaxation-assisted');assert.equal(spec.bulk_reference.parent_type,1);
 assert.equal(spec.bulk_reference.interstitial_element,'O');assert.equal(spec.bulk_reference.concentration,100);
 assert.equal(spec.gc_minimization.ftol_eV_A,1e-6);assert.equal(spec.mu_eV,undefined);
 assert.match(files['potential.mod'],/FeO.yace Fe Co O/);
 assert.throws(()=>MC.gcSettings(stage,{...data.metadata,parent_element:null},mapping),/native parent/);
 assert.throws(()=>MC.gcSettings(stage,data.metadata,mapping,{totalStages:2}),/standalone/);
 assert.throws(()=>MC.gcSettings({...stage,gc_reservoir:{...stage.gc_reservoir,concentration:1e6}},data.metadata,mapping),/sublattice/);
 assert.throws(()=>MC.gcSettings({...stage,pairRole:'mc'},data.metadata,mapping),/static/);
 assert.throws(()=>MC.gcSettings(stage,{...data.metadata,frozen_atom_ids:[1]},mapping),/frozen/);
 const legacy=MC.gcSettings({...stage,gc_sampling:undefined,gc_reservoir:undefined,mu_eV:-1},data.metadata,mapping);
 assert.deepEqual(legacy,{gc_sampling:'static',mu_eV:-1});
});
test('GC sweep packages one shared reference with independent eight-rank production tasks',async()=>{
 const header='elements: [Co, Fe, Mn, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n';
 const mapping=['Fe','Co','O'],potential=new File([header],'FeO.yace');
 const stage={kind:'fixed_site_gcmc',attempts:100,temperature_K:600,seed:42,interstitial_type:3,gc_sampling:'static',gc_reservoir:{mode:'bulk_concentration',unit:'ppm',concentration:100,site_family:'oct',sweep_temperatures:'600,900',sweep_concentrations:'100,200'},tokens:[]};
 const p={data:new File([data.data],'structure.data'),metadata:data.metadata,mcSiteManifest:manifest,potentialFiles:[potential],studySettings:{intent:'diagnostics',replicas:5,seed:42},design:{structure:{atom_style:'atomic',atom_count:structure.n,boundary:['p','p','p'],atom_types:Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e}]))},potential:{manual:{pair_style:'pace',files:['FeO.yace'],atom_type_mapping:mapping},commands:A.commands('FeO.yace',header,mapping)},protocol:[stage]}};
 p.compiled={schema_version:5,files:await C.compile(p,load)};
 const Package=require('../../src/package');
 const job={job_name:'gc',environment:'hpc',scheduler:'slurm',nodes:1,mpi_processes_per_node:8,threads_per_process:1,replica_execution:'array',replica_count:20,walltime:'01:00:00',mc_mpi_launcher:'mpirun -np {ranks}'};
 const blob=await Package.build(p,job,'','','gc-test',null,'# configure','# bootstrap');
 const b=Buffer.from(await blob.arrayBuffer()), entries={};let pos=0;
 while(b.readUInt32LE(pos)===0x04034b50){const len=b.readUInt16LE(pos+26),size=b.readUInt32LE(pos+18),name=b.toString('utf8',pos+30,pos+30+len);pos+=30+len+b.readUInt16LE(pos+28);entries[name]=b.toString('utf8',pos,pos+size);pos+=size;}
 assert.match(entries['gc/gc_reference.sh'],/#SBATCH --ntasks=1\n/);
 assert.match(entries['gc/gc_reference.sh'],/mc.launcher import reference_cli/);
 assert.doesNotMatch(entries['gc/gc_reference.sh'],/python3 -m mc.gc_reference/);
 assert.match(entries['gc/production.sh'],/#SBATCH --ntasks=8\n/);
 assert.match(entries['gc/production.sh'],/#SBATCH --array=1-20/);
 assert.match(entries['gc/submit.sh'],/afterok:"\$REF"/);
 assert.match(entries['gc/_execute_impl.py'],/mc.gc_condition_runner/);
 assert.ok(entries['gc/mc/gc_reference.py']);assert.ok(entries['gc/mc/gc_condition_runner.py']);
 const matrix=JSON.parse(entries['gc/configuration/gc-study.json']);assert.equal(matrix.conditions.length,4);assert.equal(matrix.replicas,5);
 assert.equal(new Set(matrix.conditions.flatMap(c=>c.researchStudy.replicas.map(r=>r.seed))).size,20);
 stage.gc_sampling='relaxation-assisted';
 p.compiled={schema_version:5,files:await C.compile(p,load)};
 for(const ranks of [1,2,4,8]){
  const ra=await Package.build(p,{...job,mpi_processes_per_node:ranks},'','','gc-test',null,'# configure','# bootstrap');
  const bytes=Buffer.from(await ra.arrayBuffer()).toString('utf8');
  assert.ok(bytes.includes('#SBATCH --ntasks='+ranks+'\n'));
  assert.ok(bytes.includes('"gc_sampling": "relaxation-assisted"'));
  assert.ok(bytes.includes('mc.launcher import reference_cli'));
 }
});
test('standalone and MC/MD share all seven ensemble combinations and GC reference settings',async()=>{
 const header='elements: [Co, Fe, Mn, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n';
 const mapping=['Fe','Co','O'],potential=new File([header],'FeO.yace');
 const base={data:new File([data.data],'structure.data'),metadata:data.metadata,mcSiteManifest:manifest,potentialFiles:[potential],design:{structure:{atom_style:'atomic',atom_count:structure.n,boundary:['p','p','p'],atom_types:Object.fromEntries(mapping.map((e,i)=>[i+1,{element:e}]))},potential:{manual:{pair_style:'pace',files:['FeO.yace'],atom_type_mapping:mapping},commands:A.commands('FeO.yace',header,mapping)}}};
 const md={kind:'dynamics',pairRole:'md',ensemble:'NVT',temp:600,endTemp:600,duration:1,dt:1,damping:.1,tokens:[]};
 for(const kind of ['canonical_swap','sgc_transmute','hybrid_c_sgc','fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc']){
  const stage={kind,attempts:100,temperature_K:600,seed:42,swap_types:[1,2],active_types:[1,2],reference_type:1,delta_mu_eV:{1:0,2:.3},interstitial_type:3,mu_eV:-1,gc_move_fraction:.3,swap_move_fraction:.4,gc_sampling:'static',tokens:[]};
  if(MC.hasGC(kind))stage.gc_reservoir={mode:'bulk_concentration',unit:'ppm',concentration:100,site_family:'oct'};
  const standalone=await C.compile({...base,design:{...base.design,protocol:[stage]}},load);
  const paired={...stage,pairRole:'mc',cycles:1};
  const hybrid=await C.compile({...base,design:{...base.design,protocol:[paired,md]}},load);
  const a=JSON.parse(standalone['mc_plan.json']).stages[0],b=JSON.parse(hybrid['mc_plan.json']).stages;
  assert.equal(b.length,2);assert.equal(b[1].kind,'lammps_input');
  for(const k of ['attempts','temperature_K','seed','swap_types','active_types','reference_type','delta_mu_eV','interstitial_type','mu_eV','gc_move_fraction','swap_move_fraction','gc_sampling','bulk_reference','gc_minimization'])assert.deepEqual(b[0][k],a[k],kind+' '+k);
  if(MC.hasGC(kind)){
   await assert.rejects(C.compile({...base,design:{...base.design,protocol:[{...paired,cycles:2},md]}},load),/one MC/);
   await assert.rejects(C.compile({...base,design:{...base.design,protocol:[{...paired,gc_sampling:'relaxation-assisted'},md]}},load),/static/);
  }else{
   const files=await C.compile({...base,design:{...base.design,protocol:[{...paired,cycles:2},md,{...paired,cycles:2,seed:43},md]}},load);
   assert.equal(JSON.parse(files['mc_plan.json']).stages.length,4);
  }
 }
});
test('GC permissions use a dedicated catalog across standalone and hybrid combinations',()=>{
 const sparse={...structure,counts:{1:structure.counts[1],2:structure.counts[2]}};
 const stale={host:[1,2],oct:[1],tet:[2]};
 for(const kind of ['fixed_site_gcmc','hybrid_c_gcmc','hybrid_sgc_gcmc','hybrid_c_sgc_gcmc']){
  const stage={kind,interstitial_type:3,swap_types:[1,2],active_types:[1,2],site_permissions:stale};
  for(const paired of [false,true]){
   const s=paired?{...stage,pairRole:'mc',cycles:1}:stage;
   assert.deepEqual(MC.permissions(s,sparse,data.metadata,[3]),{host:kind==='fixed_site_gcmc'?[]:[1,2],oct:[],tet:[],catalog:[3]});
   assert.deepEqual(MC.permissions({...s,interstitial_type:1},sparse,data.metadata,[1]).catalog,[]);
   assert.deepEqual(MC.permissions({...s,interstitial_type:null},sparse,data.metadata,[]).catalog,[]);
  }
 }
 const summary=MC.catalogPermissionInfo(manifest,sparse,data.metadata);
 assert.deepEqual(summary,{valid:true,count:manifest.sites.length,label:'Interstitial catalog',scope:'Central grain boundary only'});
 assert.equal(MC.catalogPermissionInfo(null,sparse,data.metadata).valid,false);
 assert.equal(MC.catalogPermissionInfo({...manifest,host_atom_count:1},sparse,data.metadata).count,0);
 assert.deepEqual(MC.permissions({kind:'canonical_swap',swap_types:[1,2]},sparse,data.metadata,[]),{host:[1,2],oct:[],tet:[]});
});
test('actual permission renderer shows the transferred catalog and refreshes after clearing it',()=>{
 const vm=require('node:vm');
 const html=fs.readFileSync(path.join(__dirname,'../../simulation/index.html'),'utf8');
 const script=html.slice(html.indexOf('function setGCInsertionType('),html.indexOf('function renderMCFields('));
 const sparse={...structure,counts:{1:structure.counts[1],2:structure.counts[2]}};
 function node(tag,text,parent){const n={tag,text,children:[],attrs:{},dataset:{},setAttribute(k,v){this.attrs[k]=v}};if(parent)parent.children.push(n);return n;}
 const ctx={MC,structure:sparse,meta:data.metadata,mcSiteManifest:manifest,mcSiteReading:false,mcSiteError:'',node,
  reservedFor:s=>[s.interstitial_type],reservedElements:ids=>ids,typeName:id=>['','Fe','Co','O'][id],
  renderProtocol:()=>{},stages:[]};
 vm.createContext(ctx);vm.runInContext(script,ctx);
 const walk=n=>[n,...n.children.flatMap(walk)];
 for(const pairRole of [undefined,'mc']){
  const s={kind:'fixed_site_gcmc',pairRole,cycles:1,interstitial_type:3};
  const parent=node('div','',null);ctx.renderSitePermissions(parent,s);
  const elements=walk(parent);assert.deepEqual(elements.filter(n=>n.tag==='th').map(n=>n.text),['Species','Substitutional','Catalog sites ('+manifest.sites.length.toLocaleString()+')']);
  const oxygen=elements.find(n=>n.attrs['aria-label']==='O catalog permission');
  assert.equal(oxygen.attrs['aria-pressed'],'true');assert.equal(oxygen.disabled,false);
  assert.equal(elements.find(n=>n.attrs['aria-label']==='Fe catalog permission').disabled,true);
  assert.match(elements.find(n=>Object.hasOwn(n.dataset,'catalogPermissions')).text,/Central grain boundary only/);
  assert.ok(elements.some(n=>n.text.includes('fixed-site insertion / deletion')&&n.text.includes('catalog sites')));
 }
 ctx.mcSiteManifest=null;
 const parent=node('div','',null);ctx.renderSitePermissions(parent,{kind:'fixed_site_gcmc',interstitial_type:3});
 assert.ok(walk(parent).some(n=>n.text.includes('catalog required')));
 assert.ok(walk(parent).some(n=>n.text==='Catalog sites'));
});
