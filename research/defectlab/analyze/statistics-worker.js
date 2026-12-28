importScripts('statistics.js?v=1');
onmessage=({data:d})=>{
 try{
  if(d.covariance){postMessage({covariances:d.covariance.map(c=>({id:c.id,n:c.arrays[0].length,matrix:SFStatistics.covariance(c.arrays)}))});return;}
  const chains=d.chains.map(c=>c.values),results=chains.map(a=>SFStatistics.analyze(a,d.method));
  const agreement=SFStatistics.rhat(chains);
  const suggestions=d.suggest?chains.map(a=>SFStatistics.suggest(a,d.method)):null;
  postMessage({results,agreement,suggestions});
 }catch(e){postMessage({error:e.message});}
};
