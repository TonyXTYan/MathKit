// Bounded exact directed nonnegative integer paths. No floating-point distance error.
const MAX_N=32, MAX_E=256, MAX_W=1000000, MAX_D=(MAX_N-1)*MAX_W
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x}
function list(x,lo,hi){if(!Array.isArray(x)||x.length<lo||x.length>hi)throw new RangeError('bounded array shape');return Array.from(x)}
function graph(n,edges,source){
 n=integer(n,1,MAX_N);source=integer(source,0,n-1)
 const e=list(edges,0,MAX_E).map(row=>list(row,3,3).map((x,i)=>integer(x,0,i===2?MAX_W:n-1)))
 return {n,e,source}
}
// A finite certificate: all paths have weight >= the potential; tight simple
// predecessor paths attain it; finite reachable labels form a forward-closed set.
function verified(g,distances,parents){
 const {n,e,source:s}=g
 const d=list(distances,n,n).map(x=>x===null?null:integer(x,0,MAX_D))
 const p=list(parents,n,n).map(x=>x===null?null:integer(x,0,e.length-1))
 if(d[s]!==0||p[s]!==null)return false
 for(const [u,v,w] of e)if(d[u]!==null&&(d[v]===null||d[v]>d[u]+w))return false
 for(let v=0;v<n;v++){
  if(d[v]===null){if(p[v]!==null)return false;continue}
  if(v===s)continue
  if(p[v]===null)return false
  const [u,to,w]=e[p[v]]
  if(to!==v||d[u]===null||d[v]!==d[u]+w)return false
  // A strictly decreasing distance is not required on a zero arc. Check
  // the actual predecessor graph instead, rejecting any zero-weight cycle.
  let cur=v
  for(let k=0;k<n&&cur!==s;k++){
   if(p[cur]===null)return false
   const [u,to,w]=e[p[cur]]
   if(to!==cur||d[u]===null||d[cur]!==d[u]+w)return false
   cur=u
  }
  if(cur!==s)return false
 }
 return true
}
export function verifyShortestPathCertificate(n,edges,source,distances,parents){
 try{return verified(graph(n,edges,source),distances,parents)}catch(e){if(e instanceof RangeError)return false;throw e}
}
export function shortestPathCertificate(n,edges,source){
 const g=graph(n,edges,source);n=g.n;source=g.source
 const d=Array(n).fill(null),p=Array(n).fill(null),settled=Array(n).fill(false),settledOrder=[]
 d[source]=0
 // At most n selection rounds and n scans of the bounded edge list.
 for(let step=0;step<n;step++){
  let u=-1
  for(let i=0;i<n;i++)if(!settled[i]&&d[i]!==null&&(u<0||d[i]<d[u]))u=i
  if(u<0)break
  settled[u]=true;settledOrder.push(u)
  for(let i=0;i<g.e.length;i++){
   const [a,v,w]=g.e[i];if(a!==u||settled[v])continue
   const c=d[u]+w
   if(d[v]===null||c<d[v]){d[v]=c;p[v]=i}
  }
 }
 if(!verified(g,d,p))throw new Error('internal shortest-path certificate failure')
 const paths=d.map((x,v)=>{
  if(x===null)return null
  const vertices=[v],edgeIds=[]
  while(v!==source){const i=p[v];edgeIds.push(i);v=g.e[i][0];vertices.push(v)}
  return {vertices:vertices.reverse(),edgeIds:edgeIds.reverse()}
 })
 return {distances:d,parents:p,settledOrder,paths}
}
