/* Lossless, lazy gzip support for MC traces. Existing parsers see the same
   original CSV and keep all their row, chemistry and summary checks. */
(function(root){
'use strict';
const LIMIT=512*1024*1024;
const path=f=>f.webkitRelativePath||f.resultsRelativePath||f.name;
async function expand(files){
 const raw=Array.from(files), paths=new Set(raw.map(path)), result=[];
 for(const f of raw){
  if(!['moves.csv.gz','history.csv.gz'].includes(f.name)){result.push(f);continue;}
  const p=path(f).slice(0,-3);
  if(paths.has(p))continue; // when both exist the explicit plain CSV wins
  if(typeof DecompressionStream!=='function')throw Error('This browser cannot open gzip MC traces. Decompress the .csv.gz file before importing.');
  const header=new Uint8Array(await f.slice(0,3).arrayBuffer());
  if(f.size<18||header[0]!==31||header[1]!==139||header[2]!==8)throw Error('Invalid compressed MC trace: '+path(f));
  // Exported files use one gzip member, and parser limits remain in force.
  const size=new DataView(await f.slice(-4).arrayBuffer()).getUint32(0,true);
  if(size>LIMIT)throw Error('Compressed MC trace exceeds the 512 MiB expanded limit: '+path(f));
  async function read(){
   const reader=f.stream().pipeThrough(new DecompressionStream('gzip')).getReader();
   const decoder=new TextDecoder('utf-8',{fatal:true});let total=0,parts=[];
   try{
    while(true){const {done,value}=await reader.read();if(done)break;
     total+=value.byteLength;if(total>LIMIT||total>size)throw Error('Expanded gzip trace exceeds its declared size or browser limit.');
     parts.push(decoder.decode(value,{stream:true}));
    }
    if(total!==size)throw Error('Incomplete or unsupported gzip MC trace.');
    parts.push(decoder.decode());return parts.join('');
   }catch(e){await reader.cancel().catch(()=>{});throw e;}finally{reader.releaseLock();}
  }
  result.push({name:f.name.slice(0,-3),size,resultsRelativePath:p,compressed:true,
               text:read,slice:(a,b)=>({text:async()=>(await read()).slice(a,b)})});
  paths.add(p);
 }
 return result;
}
root.SFCompressedResults={expand};if(typeof module!=='undefined')module.exports=root.SFCompressedResults;
})(globalThis);
