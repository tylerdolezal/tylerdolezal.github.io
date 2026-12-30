/* Native structure type ordering. Never apply to an already numbered file. */
(function(root){
'use strict';
const symbol=e=>typeof e==='string'&&/^[A-Z][a-z]?$/.test(e);
function order({parent,substitutional=[],interstitial=[],reserved=[]}){
 const host=[parent,...substitutional].filter(e=>e!=null&&e!=='');
 const all=[...host,...interstitial,...reserved];
 if(!all.every(symbol))throw Error('Invalid element in native species ordering.');
 const occupied=new Set([...host,...interstitial]);
 if(reserved.some(e=>occupied.has(e)))throw Error('A reserved empty species cannot also be a host or populated interstitial species.');
 return [...new Set(all)];
}
const atomTypes=species=>Object.fromEntries(species.map((e,i)=>[i+1,e]));
const api=Object.freeze({order,atomTypes,policy:'simsforge.parent-first.v1'});
root.SFSpeciesOrder=api;if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
