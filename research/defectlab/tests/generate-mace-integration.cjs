/* Developer-only: generate exact package exports from externally provided
 * trusted model and fixtures. No model or scientific data in the repository. */
const fs=require('node:fs'),path=require('node:path');
const J=require('../src/mlip-job.js');
const root=path.resolve(process.argv[2]);
const fixtures=JSON.parse(fs.readFileSync(path.join(root,'fixtures.json')));
const model=new File([fs.readFileSync(path.join(root,'potentials/mace.model'))],'mace.model');
const load=async name=>fs.readFileSync(path.join(__dirname,'../src/templates',name),'utf8');
const c={job_name:'export',environment:'hpc',scheduler:'slurm',nodes:1,mpi_processes_per_node:1,threads_per_process:1,gpus_per_node:0,replica_execution:'serial',replica_count:1,walltime:'02:00:00',memory_gb_per_node:8,account:'',queue:''};
(async()=>{
 for(const item of fixtures){
  for(const engine of ['ase','lammps']){
   const folder=path.join(root,'cases',item.id,engine);
   fs.mkdirSync(folder,{recursive:true});
   const txt=fs.readFileSync(path.join(root,'fixtures',item.id+'.data'),'utf8');
   const data=new File([txt],'structure.data');
   const structure={atom_style:'atomic',atom_types:Object.fromEntries(item.mapping.map((element,i)=>[i+1,{element}])),boundary:item.boundary,atom_count:item.count};
   const design={backend:{schema:'simsforge.backend.v1',engine,potential:'mace',device:'cpu',optimizer:engine==='ase'?'FIRE':'CG',head:'',trustedCheckpoint:true},
    potential:{manual:{pair_style:'mace',files:[model.name],atom_type_mapping:item.mapping}},structure,protocol:[item.stage]};
   const p={data,design,metadata:{frozen_atom_ids:item.fixed||[]},potentialFiles:[model],...(item.catalog?{mcSiteManifest:item.catalog}:{})};
   p.compiled={schema_version:6,files:await J.compile(p)};
   const spec=JSON.parse(p.compiled.files['ase-job.json']);
   if(spec.method.kind==='mc')spec.method.stage.validation_mode=true; // validation suite only: audit every rejection
   fs.writeFileSync(path.join(folder,'ase-job.json'),JSON.stringify(spec,null,2)+'\n');
   fs.writeFileSync(path.join(folder,'config.json'),JSON.stringify({design,job:c},null,2)+'\n');
   fs.mkdirSync(path.join(folder,'configuration'),{recursive:true});
   fs.writeFileSync(path.join(folder,'configuration','structure.data'),txt);
   fs.writeFileSync(path.join(folder,'configuration','metadata.json'),JSON.stringify(p.metadata,null,2)+'\n');
   if(p.compiled.files['mc_sites.json']){fs.mkdirSync(path.join(folder,'sims_file'),{recursive:true});fs.writeFileSync(path.join(folder,'sims_file','mc_sites.json'),p.compiled.files['mc_sites.json']);}
   // First MC case supplies a complete generated runtime template for each engine.
   const template=path.join(root,'template-'+engine+'.zip');
   if(spec.method.kind==='mc'&&!fs.existsSync(template)){
    const blob=await J.build(p,c,load);fs.writeFileSync(template,Buffer.from(await blob.arrayBuffer()));
   }
  }
 }
 console.log('Generated '+fixtures.length*2+' exact backend job specifications.');
})().catch(e=>{console.error(e);process.exitCode=1});
