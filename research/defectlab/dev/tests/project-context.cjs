const assert=require('node:assert/strict'), C=require('../../projects/context.js');
(async()=>{
 const observed=[{chemistry:'Cu–Ni',pairStyle:'eam/alloy'},{chemistry:'Fe–O',pairStyle:'pace'}];
 const suggested=C.suggested({},observed);assert.deepEqual(suggested.elements,['Cu','Ni','Fe','O']);assert.deepEqual(suggested.families,['EAM','ACE / PACE']);
 C.validate(undefined);C.validate(suggested);
 const file=new File(['fixture'],'Fe-O.yace'),m=await C.buildModel({title:'Fe-O test',family:'ACE / PACE',pairStyle:'pace',files:[file]});
 await C.verifyFiles(m,[file]);await assert.rejects(C.verifyFiles(m,[new File(['changed'],'Fe-O.yace')]),/identity/);
 await assert.rejects(C.buildModel({title:'Wrong style',family:'MACE',pairStyle:'pace',files:[]}),/Invalid/);
 C.validate({...suggested,models:[m,await C.buildModel({title:'MACE-MP',family:'MACE'})]});
 assert.throws(()=>C.validate({...suggested,elements:['Ni','XX']}),/Invalid/);
 console.log('project context: backward compatibility, observed chemistry/families, multiple model families, exact file hash verification passed');
})().catch(e=>{console.error(e);process.exit(1)});
