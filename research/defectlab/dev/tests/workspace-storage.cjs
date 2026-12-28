/* Test storage orchestration with a minimal in-memory IndexedDB transaction double.
   This does not certify the browser's real storage implementation. */
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const M=require('../../workspace/model.js');
const source=fs.readFileSync(require.resolve('../../workspace/store.js'),'utf8');
function fakeIDB(){
 const dbs=new Map();
 return {open(name){const req={};setImmediate(()=>{let map=dbs.get(name),fresh=!map;if(fresh){map=new Map();dbs.set(name,map);}
 req.result={createObjectStore(){},close(){},transaction(){const tx={error:null};let pending=0,aborted=false;const next=new Map(map);
 function abort(e){aborted=true;tx.error=e||Error('aborted');setImmediate(()=>tx.onabort?.());}
 tx.abort=()=>abort();function done(){if(!pending&&!aborted){map.clear();for(const [k,v] of next)map.set(k,v);tx.oncomplete?.();}}
 const reqOp=fn=>{const r={};pending++;setImmediate(()=>{if(aborted)return;try{r.result=fn();r.onsuccess?.();}catch(e){abort(e);}pending--;if(!pending)setImmediate(done);});return r;};
 tx.objectStore=()=>({get:k=>reqOp(()=>next.get(k)),add:(v,k)=>reqOp(()=>{if(next.has(k))throw Error('duplicate');next.set(k,v)}),delete:k=>reqOp(()=>next.delete(k))});setImmediate(done);return tx;}};
 if(fresh)req.onupgradeneeded?.();req.onsuccess?.();});return req;}};
}
function setup(){const values=new Map([['simsforge:research-projects:v1','[{"id":"legacy"}]']]);const localStorage={getItem:k=>values.get(k)??null,setItem:(k,v)=>values.set(k,v)};const root={SFWorkspaceModel:M,localStorage,indexedDB:fakeIDB(),document:{currentScript:{src:'https://example.com/research/defectlab/workspace/store.js'}},URL,Blob,File,btoa,atob,Uint8Array,Array,Map,Set,JSON,Error};root.window=root;vm.runInNewContext(source,root);return {S:root.SFWorkspaceStore,localStorage};}
(async()=>{
 const {S,localStorage}=setup();S.read();let p=S.insert(M.create({title:'Fe-O',objective:'',elements:['Fe','O'],families:[],methods:[]}));
 const file=new File(['test\n\n1 atoms\n1 atom types\n0 3 xlo xhi\n0 3 ylo yhi\n0 3 zlo zhi\nMasses\n1 55.845 # Fe\nAtoms # atomic\n1 1 0 0 0\n'],'clean.data');
 const a=await M.asset(p,{title:'Clean Fe',data:file,metadata:{count:1,composition:{Fe:1}},sites:{sites:[]}});p=await S.addAsset(p,a.record,a.payload);
 assert.equal(p.structures.length,1);assert.equal((await S.get(p.id,a.record.id)).data.size,file.size);assert.equal(S.read()[0].structures.length,1);
 const b=await S.exportBundle(p),other=setup();other.S.read();
 const imported=await other.S.importBundle(b);assert.equal(imported.id,p.id);await M.verified(imported.structures[0],await other.S.get(imported.id,a.record.id));
 await assert.rejects(other.S.importBundle(b),/already exists/);
 const tampered=JSON.parse(await b.text());tampered.assets[0].metadata.count=2;
 const third=setup();third.S.read();await assert.rejects(third.S.importBundle(new Blob([JSON.stringify(tampered)])),/checksum/);assert.equal(third.S.read().length,0);
 const build=M.addBuild(p,'standard');p=S.update(p);assert.equal(JSON.parse(await (await S.exportBundle(p)).text()).project.builds.length,0);
 localStorage.setItem(M.KEY,'[]');assert.throws(()=>S.update(p),/changed/);
 assert.equal(localStorage.getItem('simsforge:research-projects:v1'),'[{"id":"legacy"}]');
 console.log('workspace storage orchestration: save, export, checked import, tamper rejection, write conflict and v1 isolation passed');
})().catch(e=>{console.error(e);process.exit(1)});
