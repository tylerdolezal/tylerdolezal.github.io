const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const mod=require('../src/ase-export.js');
const options={name:'ase-test',potential:'emt',device:'cpu',method:{kind:'energy'},
 mapping:['Ni'],boundary:['p','p','p'],threads:2,runtime:'slurm',walltime:'01:00:00',memory:4};
const runner=fs.readFileSync(path.join(__dirname,'../src/templates/ase_runtime.py'),'utf8');
const source=new File(['Ni\n\n1 atoms\n1 atom types\n\n0 4 xlo xhi\n0 4 ylo yhi\n0 4 zlo zhi\n\nMasses\n\n1 58.69\n\nAtoms # atomic\n\n1 1 1 1 1\n'],'structure.data');
(async()=>{
 const spec=mod.createSpec(options);
 assert.equal(spec.backend.engine,'ase');
 assert.match(mod.schedulerScript(options.name,spec,'slurm','01:00:00',4),/#SBATCH --ntasks=1\n/);
 assert.throws(()=>mod.createSpec({...options,boundary:['p','s','p']}));
 assert.throws(()=>mod.createSpec({...options,method:{kind:'md'}}));
 assert.throws(()=>mod.createSpec({...options,device:'cuda'}));
 assert.throws(()=>mod.createSpec({...options,threads:0}));
 const zip=await mod.build(options,source,runner);
 assert(zip.size>runner.length);
 await assert.rejects(()=>mod.build({...options,mapping:['Ni','Al']},source,runner),/Map every declared/);
 const bytes=Buffer.from(await zip.arrayBuffer());
 if(process.argv[2])fs.writeFileSync(process.argv[2],bytes);
 console.log('ASE export contract passed.');
})().catch(e=>{console.error(e);process.exitCode=1;});
