// Exact bounded directed flow, residual BFS and independent primal/dual certificate.
const integer=(x,lo,hi)=>{if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;};
function list(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('shape');return Array.from(x);}
function graph(n,edges,s,t){
 n=integer(n,2,10);s=integer(s,0,n-1);t=integer(t,0,n-1);if(s===t)throw new RangeError('distinct source and sink');
 const e=list(edges,0,32).map(row=>{const [u,v,c]=list(row,3,3).map((x,i)=>integer(x,0,i===2?16:n-1));if(u===v)throw new RangeError('self loops not supported');return [u,v,c];});
 return {n,e,s,t};
}
function checked(g,flows,sourceSide,value){
 const {n,e,s,t}=g;value=integer(value,0,512);
 const f=list(flows,e.length,e.length).map((v,i)=>integer(v,0,e[i][2]));
 const cut=list(sourceSide,1,n-1).map(v=>integer(v,0,n-1)),side=new Set(cut);
 if(side.size!==cut.length||!side.has(s)||side.has(t))return false;
 const bal=Array(n).fill(0);let cap=0;
 for(let i=0;i<e.length;i++){const [u,v,c]=e[i];bal[u]+=f[i];bal[v]-=f[i];if(side.has(u)&&!side.has(v))cap+=c;}
 return cap===value&&bal.every((b,v)=>b===(v===s?value:v===t?-value:0));
}
/** Verify a candidate feasible edge flow + separating cut of equal value, without running optimizer. */
export function verifyMaxFlowCertificate(n,edges,s,t,flows,sourceSide,value){
 try{return checked(graph(n,edges,s,t),flows,sourceSide,value);}catch(err){if(err instanceof RangeError)return false;throw err;}
}
function residualBfs(g,f){
 const {n,e,s}=g,seen=Array(n).fill(false),parent=Array(n).fill(null),queue=[s];seen[s]=true;
 for(let h=0;h<queue.length;h++){const u=queue[h];
  for(let i=0;i<e.length;i++){const [a,b,c]=e[i];let v=-1,dir=0;
   if(a===u&&f[i]<c){v=b;dir=1;}else if(b===u&&f[i]>0){v=a;dir=-1;}
   if(v>=0&&!seen[v]){seen[v]=true;parent[v]=[u,i,dir];queue.push(v);}
  }
 }
 return {seen,parent};
}
/** Deterministic BFS by original input edge ID. Supports parallel/antiparallel edges. */
export function maxFlowCertificate(n,edges,s,t){
 const g=graph(n,edges,s,t),e=g.e,f=Array(e.length).fill(0),augmentations=[];
 let value=0;const bound=e.reduce((a,x)=>a+(x[0]===s?x[2]:0),0);
 while(true){
  const {seen,parent}=residualBfs(g,f);
  if(!seen[t]){
   const sourceSide=seen.flatMap((x,i)=>x?[i]:[]),cutEdges=e.flatMap(([u,v],i)=>seen[u]&&!seen[v]?[i]:[]),cutCapacity=cutEdges.reduce((a,i)=>a+e[i][2],0);
   if(!checked(g,f,sourceSide,value)||cutCapacity!==value)throw new Error('primal/dual certificate');
   return {flows:f,value,sourceSide,cutEdges,cutCapacity,augmentations};
  }
  let v=t,delta=bound+1;const path=[v],edgeIds=[],directions=[];
  while(v!==s){const [u,i,dir]=parent[v];delta=Math.min(delta,dir===1?e[i][2]-f[i]:f[i]);path.push(u);edgeIds.push(i);directions.push(dir);v=u;}
  path.reverse();edgeIds.reverse();directions.reverse();
  if(delta<=0||value+delta>bound||augmentations.length>=bound)throw new Error('augmentation bound');
  for(let j=0;j<edgeIds.length;j++)f[edgeIds[j]]+=directions[j]*delta;
  value+=delta;augmentations.push({path,edgeIds,directions,bottleneck:delta});
 }
}
