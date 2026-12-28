const assert=require('node:assert/strict');
const M=require('../../workspace/model.js');
const atomic=(symbol='Fe')=>`test

2 atoms
1 atom types

0 3 xlo xhi
0 3 ylo yhi
0 3 zlo zhi

Masses

1 55.845 # ${symbol}

Atoms # atomic

1 1 0 0 0
2 1 1 1 1
`;
(async()=>{
const p=M.create({title:'O in Fe',objective:'',elements:['Fe','O'],families:['ACE / PACE'],methods:['Reservoir-coupled MC']});
M.validate(p);assert.equal(p.structures.length,0);
M.addPreset(p,'Pure Fe',{Fe:100});M.addPotential(p,'Fe model','ACE / PACE','1',['Fe']);
const a=await M.asset(p,{title:'Clean slab',data:new File([atomic()],'structure.data'),metadata:{count:2,composition:{Fe:2},geometry:'slab'},sites:{sites:[{id:'S1'}]}});
p.structures.push(a.record);const i=M.addInvestigation(p,{title:'O adsorption',method:'Reservoir-coupled MC',structureId:a.record.id,potentialId:p.potentials[0].id});M.validate(p);
assert.deepEqual(a.record.composition,{Fe:2});assert.equal(a.record.atomCount,2);assert.ok(M.compatibility(p,i).some(x=>x.includes('additional evolving species')));
await M.verified(a.record,a.payload);
await assert.rejects(M.verified(a.record,{...a.payload,data:new File([atomic('Ni')],'structure.data')}),/checksum/);
await assert.rejects(M.verified(a.record,{...a.payload,sites:{sites:[]}}),/checksum/);
await assert.rejects(M.asset(p,{title:'Wrong chemistry',data:new File([atomic('Ni')],'s.data')}),/chemical domain/);
assert.throws(()=>M.inspectData(atomic(),{count:2,composition:{O:2}}),/composition/);
assert.throws(()=>M.inspectData(atomic().replace('2 1 1 1 1','1 1 1 1 1')),/coordinate/);
assert.throws(()=>M.validate({...p,elements:['O']}),/chemical domain/);
assert.throws(()=>M.validate({...p,investigations:[{...i,structureId:'missing'}]}),/Missing structure/);
assert.throws(()=>M.validate({...p,presets:[{...p.presets[0],composition:{Fe:70,O:20}}]}),/100 at%/);
const derived=await M.asset(p,{title:'Derived Fe slab',data:new File([atomic()],'structure.data'),parentId:a.record.id});p.structures.push(derived.record);
assert.notEqual(derived.record.id,a.record.id);assert.equal(derived.record.sha256,a.record.sha256);M.validate(p);
console.log('workspace model: domain, exact bytes, candidate metadata, immutable IDs, references, validation passed');
})().catch(e=>{console.error(e);process.exit(1)});
