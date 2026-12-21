/* Preliminary header validation for LAMMPS ACE/YACE coefficients.
 * The complete numerical model is validated by LAMMPS run 0 in preflight. */
(function(root){
'use strict';
function elements(text){
 if(typeof text!=='string')return [];
 const matches=[...text.matchAll(/^elements\s*:\s*\[([^\]\r\n]+)\]\s*(?:#.*)?$/gm)];
 if(matches.length!==1||!/^embeddings\s*:/m.test(text)||!/^bonds\s*:/m.test(text)||!/^functions\s*:/m.test(text))return [];
 const list=matches[0][1].split(',').map(v=>v.trim().replace(/^['"]|['"]$/g,''));
 return list.length&&new Set(list).size===list.length&&list.every(v=>/^[A-Z][a-z]?$/.test(v))?list:[];
}
function commands(name,text,mapping){
 if(!/^[A-Za-z0-9_.+-]+\.yace$/i.test(name))throw Error('Use one safely named .yace ACE coefficient file.');
 const available=elements(text);
 if(!available.length)throw Error('Invalid YACE header: expected elements, embeddings, bonds and functions.');
 if(!Array.isArray(mapping)||!mapping.length||mapping.some(e=>!available.includes(e)))throw Error('ACE potential does not contain every mapped atom type. Available: '+available.join(', ')+'.');
 return 'pair_style pace\npair_coeff * * '+name+' '+mapping.join(' ')+'\n';
}
const api=Object.freeze({elements,commands});root.SFACE=api;
if(typeof module==='object'&&module.exports)module.exports=api;
})(globalThis);
