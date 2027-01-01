/* Expected hashes from the untouched production-base compiler, 084b121. */
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const current=require('../src/compiler.js');
const load=async(name)=>fs.readFileSync(path.join(__dirname,'../src/templates',name),'utf8');
const data=new Blob(['test\n\n2 atoms\n2 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\nMasses\n\n1 58.69 # Ni\n2 26.98 # Al\n\nAtoms # atomic\n\n1 1 1 1 1\n2 2 2 2 2\n']);
const potentialFile=new File(['one\ntwo\nthree\n2 Ni Al\n'],'NiAl.eam.alloy');
const design={structure:{boundary:['p','p','p'],atom_style:'atomic',atom_count:2},potential:{manual:{files:[potentialFile.name],pair_style:'eam/alloy',atom_type_mapping:['Ni','Al']},commands:'pair_style eam/alloy\npair_coeff * * '+potentialFile.name+' Ni Al'}};
const min={kind:'minimization',algorithm:'cg',etol:0,ftol:.01,iterations:100,evaluations:100};
const md={kind:'dynamics',ensemble:'NVT',duration:1,dt:1,temp:300,damping:.1};
const mc={kind:'canonical_swap',attempts:100,seed:42,temperature_K:600,swap_types:[1,2],snapshot_every:0};
const protocols=[[min],[md],[min,md],[mc],[min,mc,md]];
const expected=[
 'a7112df6d6941d4a6d4319ebbfbaf3306989065f633f13a270797c07d2ebc923','e9462959354fd0ca9b274fc06a4f5383bb6d7f7040bbc99e61d81c8a9dc7dc0d','1b81a89712417a23eaf76f3df6b56b626752e2ada1a351f3e1168d066298caca','e187963d9dfe21d301c05a4fcc8d3d89d527de836fb8c798dca078e2e35bff83','d0c4813bacb47e8d035c07c01b80d79268c0f5b83af6344d5f5f07de2be0705d'
];
const hash=files=>crypto.createHash('sha256').update(JSON.stringify(Object.entries(files).sort(([a],[b])=>a.localeCompare(b,'en')))).digest('hex');
(async()=>{
 const compiler=process.env.BASELINE_COMPILER?require(process.env.BASELINE_COMPILER):current;
 for(let i=0;i<protocols.length;i++){
  const p={data,potentialFiles:[potentialFile],design:{...design,protocol:protocols[i]}};
  const files=await compiler.compile(p,load);
  if(process.env.BASELINE_COMPILER){console.log(hash(files));continue;}
  assert.equal(hash(files),expected[i]);
  assert.deepEqual(await current.compile({...p,design:{...p.design,backend:{schema:'simsforge.backend.v1',engine:'lammps',potential:'eam/alloy'}}},load),files);
  await assert.rejects(()=>current.compile({...p,design:{...p.design,backend:{schema:'simsforge.backend.v1',engine:'ase',potential:'mace'}}},load),/native compiler/);
 }
 if(!process.env.BASELINE_COMPILER)console.log('Five native compiler regressions passed.');
})().catch(e=>{console.error(e);process.exitCode=1;});
