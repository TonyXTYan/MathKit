// Exact bounded planar general-position geometry. BigInt intermediates.
const cross=(a,b)=>a[0]*b[1]-a[1]*b[0]
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]]
const norm=a=>a[0]*a[0]+a[1]*a[1]
const orient=(a,b,c)=>cross(sub(b,a),sub(c,a))
const incircle=(a,b,c,d)=>{
  const u=sub(a,d),v=sub(b,d),w=sub(c,d)
  return norm(u)*cross(v,w)-norm(v)*cross(u,w)+norm(w)*cross(u,v)
}
const abs=x=>x<0n?-x:x
function gcd(a,b){a=abs(a);b=abs(b);while(b!==0n){[a,b]=[b,a%b]}return a}
function rat(n,d){const g=gcd(n,d);return [String(n/g),String(d/g)]}
const pair=(a,b)=>a<b?[a,b]:[b,a]
const key=(a,b)=>pair(a,b).join(',')
const fail=(kind,indices)=>({valid:false,witness:{kind,indices}})
function check(t){if(!t)throw new Error('internal geometry certificate failure')}
export function delaunayVoronoi(sites){
  if(!Array.isArray(sites)||sites.length<3||sites.length>12)throw new RangeError('3–12 sites required')
  const p=Array.from(sites,s=>{
    if(!Array.isArray(s)||s.length!==2)throw new RangeError('integer coordinate pair required')
    return Array.from(s,x=>{if(!Number.isSafeInteger(x)||Math.abs(x)>100000)throw new RangeError('coordinate outside bounded integer domain');return BigInt(x)})
  })
  const n=p.length, ids=Array.from({length:n},(_,i)=>i)
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(norm(sub(p[i],p[j]))===0n)return fail('duplicate',[i,j])
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(orient(p[i],p[j],p[k])===0n)return fail('collinear',[i,j,k])
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)if(incircle(p[i],p[j],p[k],p[l])===0n)return fail('cocircular',[i,j,k,l])
  const triangles=[], em=new Map()
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
    const t=orient(p[i],p[j],p[k])>0n?[i,j,k]:[i,k,j]
    const [a,b,c]=t.map(v=>p[v])
    if(ids.some(q=>!t.includes(q)&&incircle(a,b,c,p[q])>=0n))continue
    const u=sub(b,a),v=sub(c,a),D=2n*cross(u,v)
    const x=norm(u)*v[1]-norm(v)*u[1], y=u[0]*norm(v)-v[0]*norm(u)
    const X=D*a[0]+x,Y=D*a[1]+y,r=x*x+y*y
    check(D>0n)
    for(const q of ids){
      const gap=norm([D*p[q][0]-X,D*p[q][1]-Y])-r
      check(t.includes(q)?gap===0n:gap>0n)
    }
    const ti=triangles.length
    triangles.push({sites:t,center:{x:rat(X,D),y:rat(Y,D)},radiusSquared:rat(r,D*D)})
    for(let e=0;e<3;e++){const a=t[e],b=t[(e+1)%3],k=key(a,b);if(!em.has(k))em.set(k,[]);em.get(k).push([a,b,ti])}
  }
  const edges=[],voronoiEdges=[],next=new Map(),used=new Set()
  for(const [k,arr] of [...em.entries()].sort((a,b)=>{const x=a[0].split(',').map(Number),y=b[0].split(',').map(Number);return x[0]-y[0]||x[1]-y[1]})){
    const sites=k.split(',').map(Number),[i,j]=sites;used.add(i);used.add(j)
    check(arr.length===1||arr.length===2)
    edges.push({sites,triangles:arr.map(v=>v[2])})
    if(arr.length===2){
      check(arr[0][0]===arr[1][1]&&arr[0][1]===arr[1][0])
      voronoiEdges.push({sites,type:'segment',vertices:arr.map(v=>v[2])})
    }else{
      const [a,b,t]=arr[0];check(!next.has(a));next.set(a,b)
      check(ids.every(q=>q===a||q===b||orient(p[a],p[b],p[q])>0n))
      const [dx,dy]=sub(p[b],p[a]),g=gcd(dx,dy)
      voronoiEdges.push({sites,type:'ray',vertex:t,direction:[Number(dy/g),Number(-dx/g)]})
    }
  }
  check(used.size===n&&next.size>=3)
  const hull=[],first=Math.min(...next.keys());let cur=first
  do{check(next.has(cur)&&!hull.includes(cur));hull.push(cur);cur=next.get(cur)}while(cur!==first)
  check(hull.length===next.size&&triangles.length===2*n-2-hull.length&&edges.length===3*n-3-hull.length&&n-edges.length+triangles.length===1)
  for(let h=0;h<edges.length;h++)for(let z=h+1;z<edges.length;z++){
    const [a,b]=edges[h].sites,[c,d]=edges[z].sites
    if(a===c||a===d||b===c||b===d)continue
    check(!(orient(p[a],p[b],p[c])*orient(p[a],p[b],p[d])<0n&&orient(p[c],p[d],p[a])*orient(p[c],p[d],p[b])<0n))
  }
  return {valid:true,triangles,edges,hull,voronoiEdges}
}
