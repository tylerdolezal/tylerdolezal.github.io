const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const E=require('../energy/core.js'),A=require('../src/ace.js'),J=require('../src/mlip-job.js');
const read=async name=>fs.readFileSync(path.join(__dirname,'../src/templates',name),'utf8');
const text=process.env.SF_MLIP_FIXTURE?fs.readFileSync(process.env.SF_MLIP_FIXTURE,'utf8'):'fixture\n\n2 atoms\n1 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\nMasses\n\n1 58.6934 # Ni\n\nAtoms # atomic\n\n1 1 3 3 3\n2 1 5.5 3 3\n';
const data=new File([text],'Ni.data'),structure=E.parse(text,{});
const b={schema:'simsforge.backend.v1',engine:'ase',potential:'emt',device:'cpu',optimizer:'FIRE',head:'',trustedCheckpoint:false};
const c={job_name:'mlip-emt',environment:'hpc',scheduler:'slurm',nodes:1,mpi_processes_per_node:1,threads_per_process:1,gpus_per_node:0,replica_execution:'serial',replica_count:1,walltime:'01:00:00',memory_gb_per_node:4,account:'',queue:''};
const design={backend:b,potential:{manual:{pair_style:'emt',files:[],atom_type_mapping:['Ni']}},structure:{atom_style:'atomic',atom_types:{1:{element:'Ni'}},boundary:['p','p','p'],atom_count:structure.atoms.length},protocol:[{kind:'minimization',ftol:.07,iterations:250}]};
(async()=>{
 const p={data,design,potentialFiles:[]};p.compiled={schema_version:6,files:await J.compile(p)};
 const spec=JSON.parse(p.compiled.files['ase-job.json']);assert.equal(spec.backend.engine,'ase');assert.equal(spec.method.algorithm,'FIRE');
 assert.equal(J.resources({...c,gpus_per_node:1},design).length,1);
 await assert.rejects(()=>J.compile({...p,design:{...design,protocol:[{kind:'dynamics',ensemble:'NVT'}]}}),/not yet validated/);
 const zip=await J.build(p,c,read);assert.ok(zip.size>10000);
 const bytes=Buffer.from(await zip.arrayBuffer());assert.ok(bytes.includes(Buffer.from('source ./mlip-environment.sh')));
 assert.ok(bytes.includes(Buffer.from('--dry-run')));
 const cases=[{uid:'one',label:'Bulk',structure,boundary:['p','p','p'],relax:'fixed',metadata:{}},{uid:'two',label:'Perturbed',structure:structuredClone(structure),boundary:['p','p','p'],relax:'fixed',metadata:{}}];
 cases[1].structure.atoms[0].p[0]+=.05;
 const energy=E.compile(cases,null,'','emt',['p','p','p'],{relax:'fixed',ftol:.07,maxiter:250,maxeval:1000,ptol:100},b);
 energy.compiled={schema_version:6,files:await J.compile(energy)};
 const doc=JSON.parse(energy.compiled.files['mlip-comparison.json']);assert.equal(doc.cases.length,2);assert.equal(doc.cases[1].id,'C002');
 const z2=await J.build(energy,{...c,job_name:'mlip-comparison',replica_count:2},read);
 const z3=await J.build(energy,{...c,job_name:'mlip-array',replica_count:2,replica_execution:'array',energy_concurrency:2},read);
 assert.ok(Buffer.from(await z3.arrayBuffer()).includes(Buffer.from('#SBATCH --array=1-2%2')));
 if(process.argv[2]){fs.mkdirSync(process.argv[2],{recursive:true});fs.writeFileSync(path.join(process.argv[2],'mlip-emt.zip'),bytes);fs.writeFileSync(path.join(process.argv[2],'mlip-comparison.zip'),Buffer.from(await z2.arrayBuffer()));fs.writeFileSync(path.join(process.argv[2],'mlip-array.zip'),Buffer.from(await z3.arrayBuffer()));}
 console.log('Inherited MLIP design, package and energy comparison tests passed.');
})().catch(e=>{console.error(e);process.exitCode=1;});
