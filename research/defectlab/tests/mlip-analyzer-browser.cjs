const {chromium}=require('playwright'),assert=require('node:assert/strict'),fs=require('node:fs');
const root=process.env.SIMFORGE_TEST_URL||'http://localhost:8765/research/defectlab/';
(async()=>{
 const browser=await chromium.launch({headless:true,args:['--no-sandbox']});
 try{
  const context=await browser.newContext(),p=await context.newPage(),errors=[];p.on('pageerror',e=>errors.push(e.message));
  await p.goto(root+'analyze/index.html');
  const result={schema:'simsforge.ase-result.v1',backend:{engine:'ase',potential:'mace',model_sha256:'a'.repeat(64),head:'Default'},status:'complete',method:{kind:'minimize'},atom_count:32,initial_energy_eV:-180,final_energy_eV:-181,energy_per_atom_eV:-181/32,max_force_eV_A:.04,volume_A3:351,pressure_bar:5000,relaxation:{algorithm:'FIRE',target_fmax_eV_A:.05,achieved_fmax_eV_A:.04}};
  const source=process.env.SF_STATIC_RESULT?fs.readFileSync(process.env.SF_STATIC_RESULT):Buffer.from(JSON.stringify(result));
  await p.locator('#resultFiles').setInputFiles({name:'summary.json',mimeType:'application/json',buffer:source});
  await p.locator('#staticOutput').waitFor();
  assert.match(await p.locator('#staticContent').innerText(),/Final total energy/);
  assert.match(await p.locator('#staticContent').innerText(),/Maximum mobile force/);
  assert.equal(errors.length,0);
  console.log('Static calculator result import passed on Chromium.');
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1});
