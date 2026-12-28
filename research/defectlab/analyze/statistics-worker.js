importScripts('statistics.js?v=2');
onmessage=({data:d})=>{
 try{
  if(d.sgc){
   const {chains,types,temperature,activeCount,reference}=d.sgc,diagnostics={};
   for(let i=0;i<types.length;i++){
    const values=chains.map(c=>c.arrays[i]),stats=values.map(a=>SFStatistics.analyze(a,'mc')),agreement=SFStatistics.rhat(values);
    const reliable=stats.every(s=>s.status==='estimated')&&agreement.value!==null&&agreement.value<=1.01;
    diagnostics[types[i]]={rhat:agreement.value,reliable,min_ess:stats.every(s=>s.ess!==null)?Math.min(...stats.map(s=>s.ess)):null,
      correlated_standard_error:stats.every(s=>s.mcse!==null)?Math.sqrt(stats.reduce((a,s)=>a+s.mcse*s.mcse,0))/stats.length:null,
      chains:stats.map((s,j)=>({id:chains[j].id,seed:chains[j].seed,n:s.n,g:s.g,ess:s.ess,mcse:s.mcse,status:s.status,mean:s.mean}))};
   }
   const reliable=Object.values(diagnostics).every(v=>v.reliable),nonref=types.filter(t=>t!==reference),idx=nonref.map(t=>types.indexOf(t));
   const degrees=chains.reduce((a,c)=>a+c.arrays[0].length-1,0);
   let susceptibility=null;
   if(degrees>0&&chains.every(c=>c.arrays[0].length>1)){
    const matrices=chains.map(c=>SFStatistics.covariance(idx.map(i=>c.arrays[i])));
    susceptibility={types:nonref,matrix:idx.map((_,i)=>idx.map((_,j)=>matrices.reduce((a,m,k)=>a+m[i][j]*(chains[k].arrays[0].length-1),0)/degrees*activeCount/(8.617333262145e-5*temperature))),conditional:true,sampling_screen_pass:reliable};
   }
   postMessage({schema:'simsforge.sgc-correlated-sampling.v1',window:'final_half_post_attempts',cadence_attempts:1,reliable,diagnostics,susceptibility_fraction_per_eV:susceptibility});return;
  }
  if(d.covariance){postMessage({covariances:d.covariance.map(c=>({id:c.id,n:c.arrays[0].length,matrix:SFStatistics.covariance(c.arrays)}))});return;}
  const chains=d.chains.map(c=>c.values),results=chains.map(a=>SFStatistics.analyze(a,d.method,{fullACF:!d.suggest}));
  const agreement=SFStatistics.rhat(chains);
  const suggestions=d.suggest?chains.map(a=>SFStatistics.suggest(a,d.method)):null;
  postMessage({results,agreement,suggestions},results.flatMap(r=>r.fullACF?[r.fullACF.buffer]:[]));
 }catch(e){postMessage({error:e.message});}
};

