// Exact rational unit-quaternion reference for finite SU(2) oriented transport.
const CAP=2n**26n, abs=x=>x<0n?-x:x;
function integer(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError("bounded integer");return BigInt(x);}
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b];}return a;}
function canonical(q){
 const d=q.reduce((g,x)=>gcd(g,x),0n);if(!d)throw new RangeError("zero homogeneous tuple");
 const r=q.map(x=>x/d);
 if(r[4]<=0n||r.some(x=>abs(x)>CAP))throw new RangeError("quaternion primitive cap exceeded");
 if(r.slice(0,4).reduce((s,x)=>s+x*x,0n)!==r[4]*r[4])throw new RangeError("not a unit quaternion");
 return r;
}
function quat(q){
 if(!Array.isArray(q)||q.length!==5)throw new RangeError("five unit-quaternion integers");
 const r=Array.from(q,(x,i)=>integer(x,i===4?1:-Number(CAP),Number(CAP)));
 return canonical(r);
}
const id=()=>[1n,0n,0n,0n,1n];
function mul(p,q){
 const [a,b,c,d,s]=p,[e,f,g,h,t]=q;
 return canonical([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e,s*t]);
}
const inv=([a,b,c,d,s])=>[a,-b,-c,-d,s];
const eq=(p,q)=>p.every((x,i)=>x===q[i]);
const out=q=>q.map(Number);
function trace(q){const a=2n*q[0],b=q[4],g=gcd(a,b);return [Number(a/g),Number(b/g)];}
export function su2Multiply(p,q){return out(mul(quat(p),quat(q)));}
export function su2Inverse(p){return out(inv(quat(p)));}
function vertex(x){return Number(integer(x,0,15));}
function edgeSet(edges){
 if(!Array.isArray(edges)||edges.length>64)throw new RangeError("at most 64 edges");
 const lookup=new Map(),canonicalEdges=Array.from(edges,row=>{
  if(!Array.isArray(row)||row.length!==3)throw new RangeError("edge triple");
  const u=vertex(row[0]),v=vertex(row[1]),q=quat(row[2]);
  if(u===v||lookup.has(u*16+v))throw new RangeError("self/duplicate undirected edge");
  lookup.set(u*16+v,q);lookup.set(v*16+u,inv(q));return [u,v,q];
 });return {lookup,canonicalEdges};
}
function pathVertices(path){if(!Array.isArray(path)||path.length<1||path.length>33)throw new RangeError("path with 1..33 vertices");return Array.from(path,vertex);}
function transport(lookup,path){
 let q=id();const factors=[];
 for(let i=1;i<path.length;i++){const next=lookup.get(path[i-1]*16+path[i]);if(!next)throw new RangeError("missing oriented edge");q=mul(next,q);factors.push(out(next));}
 const closed=path[0]===path.at(-1);
 return {transport:out(q),steps:path.length-1,closed,trace:closed?trace(q):null,factors};
}
export function su2Transport(edges,path){const graph=edgeSet(edges),vertices=pathVertices(path);return transport(graph.lookup,vertices);}
export function su2GaugeCertificate(edges,path,gauges){
 const graph=edgeSet(edges),vertices=pathVertices(path);
 if(!Array.isArray(gauges)||gauges.length<1||gauges.length>16)throw new RangeError("1..16 site gauges");
 const gs=Array.from(gauges,quat);
 if(vertices.some(v=>v>=gs.length)||graph.canonicalEdges.some(([u,v])=>u>=gs.length||v>=gs.length))throw new RangeError("missing site gauge");
 const transformedEdges=graph.canonicalEdges.map(([u,v,q])=>[u,v,out(mul(mul(gs[v],q),inv(gs[u])))]);
 const original=transport(graph.lookup,vertices),transformed=su2Transport(transformedEdges,vertices);
 const expected=mul(mul(gs[vertices.at(-1)],quat(original.transport)),inv(gs[vertices[0]]));
 const covariance=eq(expected,quat(transformed.transport));
 const traceInvariant=original.closed?original.trace.every((v,i)=>v===transformed.trace[i]):null;
 if(!covariance||traceInvariant===false)throw new Error("exact covariance invariant failed");
 return {original,transformed,transformedEdges,expected:out(expected),covariance,traceInvariant};
}
export function su2Cocycle(qab,qbc,qac){
 const expected=mul(quat(qbc),quat(qab)),direct=quat(qac);
 return {composed:out(expected),direct:out(direct),consistent:eq(expected,direct)};
}
