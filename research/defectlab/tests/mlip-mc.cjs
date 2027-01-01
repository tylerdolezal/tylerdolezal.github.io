const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const J=require('../src/mlip-job.js'),E=require('../energy/core.js');
const read=async n=>fs.readFileSync(path.join(__dirname,'../src/templates',n),'utf8');
const coords=[];
for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)
 for(const b of [[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])coords.push([i,j,k].map((q,l)=>(q+b[l])*3.52));
const cases=[
 {kind:'canonical_swap',swap_types:[1,2]},
 {kind:'sgc_transmute',active_types:[1,2],reference_type:1,delta_mu_eV:{1:0,2:0}},
 {kind:'fixed_site_gcmc',interstitial_type:2,mu_eV:100,gc_sampling:'static'}
];
const c={job_name:'test',environment:'hpc',scheduler:'slurm',nodes:1,mpi_processes_per_node:1,threads_per_process:1,gpus_per_node:0,replica_execution:'serial',replica_count:1,walltime:'01:00:00',memory_gb_per_node:4,account:'',queue:''};
(async()=>{
 for(const model of ['emt',...(process.env.SF_MACE_MODEL?['mace']:[]),...(process.env.SF_CHGNET?['chgnet']:[])]){
 for(const mc of cases){
  const gc=mc.kind==='fixed_site_gcmc';
  const txt='fixture\n\n32 atoms\n2 atom types\n\n0 7.04 xlo xhi\n0 7.04 ylo yhi\n0 7.04 zlo zhi\n\nMasses\n\n1 58.6934 # Ni\n2 63.546 # Cu\n\nAtoms # atomic\n\n'+coords.map((p,i)=>[i+1,gc?1:i%2+1,...p].join(' ')).join('\n')+'\n';
  const stage={id:'001',attempts:10,temperature_K:500,seed:42,snapshot_every:2,observables_every:2,trace_format:'scientific',tokens:[],...mc};
  const design={backend:{schema:'simsforge.backend.v1',engine:'ase',potential:model,device:'cpu',optimizer:'FIRE',head:'',trustedCheckpoint:true,modelName:'0.3.0'},potential:{manual:{pair_style:model,files:[],atom_type_mapping:['Ni','Cu']}},structure:{atom_style:'atomic',atom_types:{1:{element:'Ni'},2:{element:'Cu'}},boundary:['p','p','p'],atom_count:32},protocol:[stage]};
  const p={data:new File([txt],'NiCu.data'),design,potentialFiles:model==='mace'?[new File([fs.readFileSync(process.env.SF_MACE_MODEL)],'mace.model')]:[]};
  if(gc)p.mcSiteManifest={schema:'simsforge.interstitial-sites.v1',frame:'gb-normal-y-depth-z',pbc:[true,true,true],bounds:{lo:[0,0,0],hi:[7.04,7.04,7.04]},host_atom_count:32,host_id_max:32,sites:[{id:'I1',position_A:[1.76,1.76,1.76],occupancy:null}]};
  p.compiled={schema_version:6,files:await J.compile(p)};
  const spec=JSON.parse(p.compiled.files['ase-job.json']);assert.equal(spec.method.kind,'mc');assert.equal(spec.method.stage.kind,mc.kind);
  if(gc)assert.ok(p.compiled.files['mc_sites.json']);
  const job_name=model+'-'+mc.kind;
  const z=await J.build(p,{...c,job_name},read);
  if(process.argv[2])fs.writeFileSync(path.join(process.argv[2],job_name+'.zip'),Buffer.from(await z.arrayBuffer()));
  console.log('Generated '+job_name);
 }
 }
})().catch(e=>{console.error(e);process.exitCode=1});
