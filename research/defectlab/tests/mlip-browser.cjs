const {chromium}=require('playwright'),assert=require('node:assert/strict');
const root=process.env.SIMFORGE_TEST_URL||'http://localhost:8765/research/defectlab/';
const text='fixture\n\n2 atoms\n1 atom types\n\n0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\nMasses\n\n1 58.6934 # Ni\n\nAtoms # atomic\n\n1 1 3 3 3\n2 1 5.5 3 3\n';
(async()=>{
 const browser=await chromium.launch({headless:true,args:['--no-sandbox']});
 try{
 const ctx=await browser.newContext({acceptDownloads:true}),p=await ctx.newPage(),errors=[];p.on('pageerror',e=>errors.push(e.message));p.on('dialog',d=>d.accept());
 await p.goto(root+'simulation/index.html');
 await p.locator('#files').setInputFiles({name:'Ni.data',mimeType:'text/plain',buffer:Buffer.from(text)});
 await p.waitForFunction(()=>document.getElementById('summary').hidden===false);
 await p.locator('#pairStyle').selectOption('emt');
 await p.locator('#savePotential').click();
 assert.match(await p.locator('#manualStatus').innerText(),/selection saved/);
 await p.evaluate(()=>{stages=[];renderProtocol();});
 console.log('Family buttons',await p.locator('#protocolPanel button').allTextContents());
 await p.getByRole('button',{name:/^Minimize$/i}).first().click();
 await p.waitForFunction(()=>window.SFDesignerState.snapshot().draftDesign.protocol.some(x=>x.kind==='minimization'));
 await p.evaluate(()=>{for(const name of ['x','y','z'])document.getElementById('b'+name).value='p';});
 await p.locator('#compileInputs').click();
 await p.waitForFunction(()=>document.getElementById('compileStatus').textContent!=='Compiling…');
 assert.match(await p.locator('#compileStatus').innerText(),/Generated and saved/);
 await p.reload();await p.waitForFunction(()=>window.SFDesignerState?.snapshot().draftDesign.potential.manual.pair_style==='emt');
 assert.equal(await p.locator('#mlipEngine').inputValue(),'ase');
 await p.locator('a.job-next').last().click();
 await p.waitForURL('**/jobs/index.html');
 await p.waitForFunction(()=>document.getElementById('packageStatus').textContent.includes('ready'));
 await p.locator('#hpc').click();
 await p.locator('#name').fill('emt-browser');
 const download=p.waitForEvent('download');
 await p.locator('#package').click();
 const file=await download;assert.equal(file.suggestedFilename(),'emt-browser.zip');
 assert.deepEqual(errors,[]);
 console.log('MLIP designer, draft restore and Job Builder browser handoff passed.');
 await p.goto(root+'energy/index.html');
 await p.locator('#upload').setInputFiles([{name:'one.data',mimeType:'text/plain',buffer:Buffer.from(text)},{name:'two.data',mimeType:'text/plain',buffer:Buffer.from(text.replace('5.5','5.6'))}]);
 await p.locator('#style').selectOption('emt');
 await p.waitForFunction(()=>!document.getElementById('continue').disabled);
 await p.locator('#continue').click();
 await p.waitForURL('**/jobs/index.html');
 await p.waitForFunction(()=>document.getElementById('packageStatus').textContent.includes('ready'));
 assert.deepEqual(errors,[]);
 console.log('Energy Comparison MLIP inherited workflow browser handoff passed.');
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1})
