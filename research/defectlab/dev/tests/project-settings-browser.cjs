const {chromium}=require('playwright'),assert=require('node:assert/strict');
const root=process.env.SIMFORGE_TEST_URL||'http://localhost:8765/research/defectlab/';
(async()=>{
const browser=await chromium.launch({headless:true,args:['--no-sandbox']});
try{
const ctx=await browser.newContext({viewport:{width:1440,height:1000}}),p=await ctx.newPage();
const errors=[];p.on('pageerror',e=>errors.push(e.message));p.on('dialog',d=>d.accept());
await p.goto(root);assert.match(await p.getByRole('link',{name:'Open projects'}).getAttribute('href'),/projects\/index.html/);
await p.getByRole('link',{name:'Open projects'}).click();await p.waitForURL('**/projects/index.html');
await p.evaluate(async()=>{
 const now=new Date().toISOString(),key='simsforge:research-projects:v1',id='validation-test';
 const stage=(id,title,status,deps)=>({id,title,method:'Other',configuration:'',conditions:'',replicas:1,criteria:'',notes:'',status,dependencies:deps,review:status==='accepted'?{decision:'accepted',evidence:'Fixture completed',date:now}:null,reviewHistory:status==='accepted'?[{decision:'accepted',evidence:'Fixture completed',date:now}]:[]});
 const plan={schema:'simsforge.project-plan.v1',id,title:'Validation of simsForge',objective:'Existing study',chemistry:'',potential:'',temperatures:'',compositions:'',created:now,updated:now,stages:[stage('cu','Cu-Ni SGC','accepted',[]),stage('fe','Fe-O adsorption','accepted',['cu']),stage('next','Next simulation','planned',['fe'])]};
 localStorage.setItem(key,JSON.stringify([plan]));
 const rows=[['cu','Cu–Ni','CuNi.eam.alloy','eam/alloy','test\ntest\ntest\n2 Cu Ni\n'],['fe','Fe–O','Fe-O.yace','pace','elements: [Fe, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n']];
 const db=await new Promise((res,rej)=>{const r=indexedDB.open('DefectLab:/research/defectlab/',1);r.onupgradeneeded=()=>r.result.createObjectStore('project');r.onsuccess=()=>res(r.result);r.onerror=()=>rej(r.error)});
 await new Promise((res,rej)=>{const t=db.transaction('project','readwrite'),s=t.objectStore('project');for(const [stage,chemistry,name,pairStyle,text] of rows){const summary={chemistry,potential:name,pairStyle,exportId:stage,replicas:1,methods:['Energy minimization'],temperatures:[],atoms:1,configuration:'BCC bulk'};localStorage.setItem('SimsForge:/research/defectlab/:research:'+id+':'+stage+':package',JSON.stringify(summary));const file=new File([text],name);s.put({schema_version:1,id:stage,design:{potential:{commands:'test fixture only',manual:{pair_style:pairStyle,files:[name],library_elements:[],atom_type_mapping:chemistry.split('–')}}},potentialFiles:[file]},'research:'+id+':'+stage);s.put({summary,blob:new Blob(['test'])},'research:'+id+':'+stage+':package');}
 const data=new File(['fixture\n\n2 atoms\n1 atom types\n\n0 3 xlo xhi\n0 3 ylo yhi\n0 3 zlo zhi\n\nMasses\n\n1 55.845 # Fe\n\nAtoms # atomic\n\n1 1 0 0 0\n2 1 1 1 1\n'],'Fe.data');s.put({schema_version:1,id:'next-draft',data,metadata:{count:2,pbc:[true,true,true],geometry:'bulk',parent:'BCC',composition:{Fe:2}}},'research:'+id+':next');t.oncomplete=res;t.onerror=()=>rej(t.error)});db.close();
});
await p.reload();await p.getByRole('button',{name:'Open project →'}).click();
await p.getByRole('heading',{name:'Validation of simsForge'}).waitFor();assert.ok(await p.getByText('CuNi.eam.alloy',{exact:false}).count());assert.ok(await p.getByText('Fe-O.yace',{exact:false}).count());assert.ok(await p.getByText('2 of 3 stages accepted').count());
await p.getByRole('button',{name:'Project settings'}).click();
assert.equal(await p.locator('#scientific-context [data-element="Fe"]').getAttribute('aria-pressed'),'true');
assert.equal(await p.locator('#scientific-context [data-element="O"]').getAttribute('aria-pressed'),'true');
await p.getByRole('button',{name:'MACE',exact:true}).click();await p.getByRole('button',{name:'Configurational studies',exact:true}).click();
await p.getByRole('button',{name:'+ Add potential or model'}).click();
let card=p.locator('#scientific-context .project-model').last();await card.getByLabel('Model / parameterization name').fill('MACE-MP planning');await card.getByLabel('Model family').selectOption('MACE');
await p.getByRole('button',{name:'+ Add potential or model'}).click();card=p.locator('#scientific-context .project-model').last();await card.getByLabel('Model / parameterization name').fill('Second Fe-O ACE');
await card.getByLabel('Model family').selectOption('ACE / PACE');await card.getByLabel('Potential files').setInputFiles({name:'Fe-O-test.yace',mimeType:'text/plain',buffer:Buffer.from('elements: [Fe, O]\nembeddings: {}\nbonds: {}\nfunctions: {}\n')});
await p.getByRole('button',{name:'Save project',exact:true}).click();await p.getByText('Project settings saved.',{exact:false}).waitFor();
const record=await p.evaluate(()=>JSON.parse(localStorage.getItem('simsforge:research-projects:v1'))[0]);assert.equal(record.id,'validation-test');assert.deepEqual(record.stages.map(s=>s.status),['accepted','accepted','planned']);assert.deepEqual(record.stages[2].dependencies,['fe']);assert.ok(record.scientificContext.families.includes('MACE'));assert.equal(record.scientificContext.models.length,2);assert.equal(record.scientificContext.models[1].files[0].sha256.length,64);
await p.reload();await p.getByText('2 of 3 stages accepted').waitFor();assert.ok(await p.getByText('Fe-O.yace',{exact:false}).count());
await p.goto(root+'simulation/index.html?rp=validation-test&stage=next');await p.locator('#project-potential-picker').waitFor();
assert.ok(await p.getByLabel('Project potential').locator('option').allTextContents().then(x=>x.some(s=>s.includes('CuNi.eam.alloy'))&&x.some(s=>s.includes('Fe-O.yace'))&&x.some(s=>s.includes('MACE-MP planning'))));
await p.getByLabel('Project potential').selectOption({label:'Second Fe-O ACE · ACE / PACE'});await p.getByRole('button',{name:'Use selected project potential'}).click();await p.getByText('Loaded Second Fe-O ACE',{exact:false}).waitFor();
assert.equal(await p.locator('#pairStyle').inputValue(),'pace');
await p.locator('#savePotential').click();await p.getByText('Preliminary checks passed.',{exact:false}).waitFor();const draft=await p.evaluate(async()=>{const d=await DLStore.get();return {files:d.draftPotentialFiles.map(f=>f.name),ready:SFStage.ready(SFStage.project,SFStage.stage),project:SFStage.get().plan.scientificContext}});assert.deepEqual(draft.files,['Fe-O-test.yace']);assert.equal(draft.ready,true);
await p.getByLabel('Project potential').selectOption({label:'CuNi.eam.alloy · from Cu-Ni SGC'});await p.getByRole('button',{name:'Use selected project potential'}).click();await p.getByText('Loaded CuNi.eam.alloy',{exact:false}).waitFor();await p.locator('#savePotential').click();await p.getByText('Invalid setfl header or missing mapped element.').waitFor();
await p.getByLabel('Project potential').selectOption({label:'Fe-O.yace · from Fe-O adsorption'});await p.getByRole('button',{name:'Use selected project potential'}).click();await p.getByText('Loaded Fe-O.yace',{exact:false}).waitFor();await p.locator('#savePotential').click();await p.getByText('Preliminary checks passed.',{exact:false}).waitFor();
console.log('Existing project stages, approvals, prerequisites, actual saved stage files, optional ML references and uploaded potential reuse passed.');
await p.goto(root+'projects/index.html');await p.getByRole('button',{name:'+ New project'}).click();await p.getByLabel('Project name').fill('Fe-O exploratory');
for(const el of ['Fe','O'])await p.locator('#scientific-context [data-element="'+el+'"]').click();await p.getByRole('button',{name:'ACE / PACE',exact:true}).click();await p.getByRole('button',{name:'Reservoir-coupled MC',exact:true}).click();await p.getByRole('button',{name:'Save project',exact:true}).click();await p.getByRole('heading',{name:'Fe-O exploratory'}).waitFor();await p.getByRole('button',{name:'+ Add stage',exact:true}).click();await p.getByLabel('Stage name').fill('GC study');await p.getByRole('button',{name:'Save stage'}).click();const ids=await p.evaluate(()=>{const pr=JSON.parse(localStorage.getItem('simsforge:research-projects:v1')).find(x=>x.title==='Fe-O exploratory');return [pr.id,pr.stages[0].id]});
await p.goto(root+'standard/index.html?rp='+ids[0]+'&stage='+ids[1]);await p.locator('#workspace-lab-chemistry').getByText('Fe · O',{exact:false}).waitFor();assert.equal(await p.locator('#parent').inputValue(),'BCC');await p.waitForFunction(()=>!document.getElementById('next').disabled);await p.locator('#next').click();await p.waitForURL('**/simulation/index.html?rp=**');await p.locator('#projectChemistryPanel').getByText('Present: Fe',{exact:false}).waitFor();const atomic=await p.evaluate(async()=>{const d=await DLStore.get();return {parsed:SFWorkspaceModel.inspectData(await d.data.text(),d.metadata),ready:SFStage.ready(SFStage.project,SFStage.stage)}});assert.deepEqual(Object.keys(atomic.parsed.composition),['Fe']);assert.equal(atomic.ready,true);
assert.deepEqual(errors,[]);console.log('New project settings, chemistry inheritance, clean Fe host, and production stage readiness passed.');
}finally{await browser.close();}
})().catch(e=>{console.error(e);process.exit(1)});
