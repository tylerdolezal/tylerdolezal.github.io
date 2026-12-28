/* Test the real shared project-stage bridge without browser-specific DOM operations. */
const vm=require('node:vm'),fs=require('node:fs'),assert=require('node:assert/strict');
const M=require('../../workspace/model.js');
const stage=fs.readFileSync(require.resolve('../../project-stage.js'),'utf8');
const p=M.create({title:'Fe-O',objective:'',elements:['Fe','O'],families:[],methods:[]});
const i=M.addInvestigation(p,{title:'GC draft'}),j=M.addInvestigation(p,{title:'Energy draft'});
const b=M.addBuild(p,'standard');M.validate(p);
const legacy={id:'legacy',title:'Existing',stages:[{id:'old1',title:'old one',status:'accepted',dependencies:[]},{id:'old2',title:'old two',status:'planned',dependencies:['old1']}]};
const data=new Map([[M.KEY,JSON.stringify([p])],['simsforge:research-projects:v1',JSON.stringify([legacy])]]);
function at(query){const ctx={window:{},URL,URLSearchParams,location:{href:'https://example.com/research/defectlab/standard/index.html'+query,search:query},document:{currentScript:{src:'https://example.com/research/defectlab/project-stage.js'},addEventListener(){}},localStorage:{getItem:k=>data.get(k)??null,setItem:(k,v)=>data.set(k,v),removeItem:k=>data.delete(k)}};vm.runInNewContext(stage,ctx);return ctx.window.SFStage;}
const a=at('?rp='+p.id+'&stage='+i.id),c=at('?rp='+p.id+'&stage='+j.id);
assert.equal(a.valid,true);assert.equal(a.workspace,true);assert.equal(a.get().plan.title,'Fe-O');
assert.ok(a.token().startsWith('workspace:'));assert.notEqual(a.token(),c.token());assert.notEqual(a.draftKey(),c.draftKey());
assert.equal(a.previous().length,0);assert.equal(a.labDraft('standard'),null);assert.equal(a.ready(p.id,i.id),false);
assert.ok(a.back().includes('/workspace/index.html?project='));
assert.ok(a.href('simulation/index.html').includes('rp='+p.id+'&stage='+i.id));
assert.equal(at('?rp='+p.id+'&stage='+b.id).get().task.title,'CrystalLab construction');
const old=at('?rp=legacy&stage=old2');assert.equal(old.valid,true);assert.equal(old.workspace,false);assert.equal(old.token(),'research:legacy:old2');assert.equal(old.ready('legacy','old2'),true);assert.equal(old.previous()[0].id,'old1');assert.ok(old.back().includes('/projects/index.html?project=legacy'));
const invalid=at('?rp='+p.id+'&stage=missing');assert.equal(invalid.valid,false);assert.throws(()=>invalid.assert(),/unavailable/);
assert.equal(at('?rp='+p.id+'&stage='+i.id+'&qs=legacy').valid,false);
assert.equal(at('').requested,false);assert.equal(at('').workspace,false);
console.log('workspace context: isolated slots, construction session, navigation, no production readiness, legacy behavior and invalid contexts passed');
