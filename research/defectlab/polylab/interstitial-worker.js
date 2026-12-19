/* Offload large grid searches: the page stays responsive during refinement. */
importScripts('interstitial.js?v=poly-starter1');
self.onmessage=({data})=>{
 try { self.postMessage({result:self.PolyLabInterstitial.scan(data.model,data.options)}); }
 catch(error){ self.postMessage({error:error.message||'Site search failed.'}); }
};
