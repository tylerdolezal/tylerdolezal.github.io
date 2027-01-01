const {test}=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const root=path.resolve(__dirname,'../..');
const read=p=>fs.readFileSync(path.join(root,p),'utf8');
test('Energy Comparison loads native ordering before geometry and generates real adsorption and segregation stacks',()=>{
 const html=read('energy/index.html');
 const scripts=[...html.matchAll(/<script[^>]*src="([^"]+)"/g)].map(m=>path.posix.normalize('energy/'+m[1].split('?')[0]));
 const geometry=scripts.indexOf('standard/geometry.js'),helper=scripts.indexOf('src/species-order.js');
 assert(helper>=0&&helper<geometry,'Browser must load species-order before geometry.');
 const fields={stackHost:'Fe',stackSolute:'O',stackParent:'BCC',stackA:'2.866',stackRatio:'1.633',stackPlane:'110',stackGB:'bcc-sigma3-112',stackSite:'oct'};
 let uid=0;
 const context=vm.createContext({structuredClone,crypto:{randomUUID:()=>String(++uid)},document:{getElementById:id=>({value:fields[id]})},SFEnergyHandoff:{}});
 // Load browser globals in actual document order; no CommonJS fallback.
 const core=new Set(['standard/interstitials.js','standard/legacy.js','polylab/core.js','polylab/frame.js','src/species-order.js','standard/geometry.js','src/energy-relationships.js','energy/core.js','slablab/adsorption.js','polylab/interstitial.js']);
 for(const script of scripts)if(core.has(script))vm.runInContext(read(script),context,{filename:script});
 // Exercise the actual UI stack generation functions while stubbing rendering only.
 const ui=read('energy/ui.js'),end=ui.indexOf('function drawStacks()');
 assert(end>0);
 vm.runInContext(ui.slice(0,end)+'\nfunction render(){};globalThis.stackTest={generateStack,cases,relationships,stacks};})();',context);
 const t=context.stackTest;
 t.generateStack('adsorption');
 const first=t.relationships[0],slab=t.cases.find(c=>c.uid===first.b),decorated=t.cases.find(c=>c.uid===first.a);
 assert.equal(first.kind,'adsorption');assert.equal(decorated.structure.atoms.length,slab.structure.atoms.length+1);
 assert.equal(decorated.structure.types[1].element,'Fe');assert.equal(decorated.structure.types[2].element,'O');
 fields.stackSolute='B';
 t.generateStack('segregation');
 const second=t.relationships[1],gb=t.cases.find(c=>c.uid===second.b),gbB=t.cases.find(c=>c.uid===second.a),bulkB=t.cases.find(c=>c.uid===second.c),bulk=t.cases.find(c=>c.uid===second.d);
 assert.equal(second.kind,'segregation');
 assert.equal(gbB.structure.atoms.length,gb.structure.atoms.length+1);
 assert.equal(bulkB.structure.atoms.length,bulk.structure.atoms.length+1);
 assert.equal(gbB.structure.types[2].element,'B');assert.equal(bulkB.structure.types[2].element,'B');
});
