/* Research project context; separate from standalone and legacy guided workflows. */
window.SFStage=(()=>{
 const root=new URL('.',document.currentScript.src),q=new URLSearchParams(location.search),project=q.get('rp'),stage=q.get('stage'),requested=project!==null||stage!==null;
 const key='simsforge:research-projects:v1',validId=x=>typeof x==='string'&&/^[a-zA-Z0-9_-]{1,100}$/.test(x);
 function get(p=project,s=stage){try{if(!validId(p)||!validId(s))return null;const plan=JSON.parse(localStorage.getItem(key)||'[]').find(x=>x.id===p),task=plan?.stages?.find(x=>x.id===s);return task?{plan,task}:null}catch{return null}}
 const valid=requested&&!!get()&&!q.has('qs');
 const token=(p=project,s=stage)=>'research:'+p+':'+s;
 const draftKey=(p=project,s=stage)=>'SimsForge:'+root.pathname+':'+token(p,s);
 function href(path,{p=project,s=stage,neb=false}={}){const u=new URL(path,root);if(validId(p)&&validId(s)){u.searchParams.set('rp',p);u.searchParams.set('stage',s);if(neb){const id=localStorage.getItem(draftKey(p,s)+':neb');if(id)u.searchParams.set('neb',id)}}return u.href}
 function back(p=project){const u=new URL('projects/index.html',root);if(p)u.searchParams.set('project',p);return u.href}
 function assert(){if(requested&&(!valid||!get()))throw Error('Research stage unavailable. Return to Projects.')}
 function setNEB(id){assert();if(valid){if(id)localStorage.setItem(draftKey()+':neb',id);else localStorage.removeItem(draftKey()+':neb')}}
 function invalidate(){if(valid)localStorage.removeItem(draftKey()+':package')}
 function previous(){const found=valid&&get();if(!found)return [];const i=found.plan.stages.findIndex(x=>x.id===stage);return found.plan.stages.slice(0,i).reverse()}
 function labDraft(lab){if(!valid||!['standard','slablab','builder','polylab'].includes(lab))return null;const k=draftKey()+':'+lab;try{const own=localStorage.getItem(k);if(own!==null)return JSON.parse(own);for(const prior of previous()){const raw=localStorage.getItem(draftKey(project,prior.id)+':'+lab);if(raw===null)continue;const data=JSON.parse(raw);if(!data||typeof data!=='object')continue;if(lab==='standard'&&data.fields?.some(f=>f.id==='mode'&&f.value==='slab'))continue;localStorage.setItem(k,raw);return data}}catch{}return null}
 function ready(p,s){const found=get(p,s);return !!found&&found.task.dependencies.every(id=>found.plan.stages.find(x=>x.id===id)?.status==='accepted')}
 function rewrite(){if(!requested)return;for(const a of document.querySelectorAll('a[href]')){const u=new URL(a.href,location.href);if(u.origin!==root.origin||!u.pathname.startsWith(root.pathname))continue;const rel=u.pathname.slice(root.pathname.length);if(location.pathname.includes('/builder/')&&a.getAttribute('href')==='../simulation/index.html')a.setAttribute('data-research-transfer','');if(rel==='index.html'){a.href=back();continue}if(!/^(custom|standard|slablab|builder|polylab|diffusion|simulation|energy|jobs)\/index\.html$/.test(rel))continue;const dest=new URL(href(rel,{neb:/^(simulation|jobs)\//.test(rel)}));for(const [k,v] of u.searchParams)if(!['rp','stage','neb'].includes(k))dest.searchParams.set(k,v);a.href=dest.href}}
 if(requested){document.addEventListener('DOMContentLoaded',()=>{rewrite();const target=document.querySelector('main');if(target){const n=document.createElement('p');n.style.cssText='padding:10px 13px;background:#e6eff5;border-radius:7px;color:#245b78;font-weight:600';const a=document.createElement('a');a.href=back();a.textContent='← Return to project';n.append(a,document.createTextNode(valid?' · '+get()?.task.title:' · Stage unavailable'));target.prepend(n)}})}
 return {root,requested,valid,project,stage,get,token,draftKey,href,back,assert,setNEB,invalidate,ready,previous,labDraft};
})();