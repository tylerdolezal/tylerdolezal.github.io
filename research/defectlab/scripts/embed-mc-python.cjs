/* Static browser ZIP export cannot inspect a directory; regenerate if modules change. */
const fs=require('node:fs'),path=require('node:path');
const root=path.resolve(__dirname,'..'),base=path.join(root,'mc');
const files=fs.readdirSync(base).filter(n=>/^[a-z_][a-z_0-9]*\.py$/.test(n)&&!n.startsWith('test_')).sort();
if(!files.includes('engine.py')||!files.includes('execute_plan.py'))throw Error('Incomplete MC Python source');
const content=Object.fromEntries(files.map(n=>[n,fs.readFileSync(path.join(base,n),'utf8')]));
fs.writeFileSync(path.join(root,'src','mc-python-assets.js'),
 `/* Generated with node scripts/embed-mc-python.cjs. */\n(function(root){\nconst files=Object.freeze(${JSON.stringify(content,null,2)});\nroot.SimsForgeMCPython=files;if(typeof module!=='undefined')module.exports=files;\n})(globalThis);\n`);
