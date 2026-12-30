// Closed polynomial DAG. Exact integer arithmetic within the interoperable safe range.
const LIM = Number.MAX_SAFE_INTEGER;
const maxNodes = 128, maxVars = 16;
function integer(x) {
  if (!Number.isSafeInteger(x)) throw new RangeError("expected exact safe integer");
  return x === 0 ? 0 : x;
}
function narrow(x) {
  if (x < -BigInt(LIM) || x > BigInt(LIM)) throw new RangeError("exact intermediate exceeds safe range");
  return Number(x);
}
const add=(a,b)=>narrow(BigInt(a)+BigInt(b)), sub=(a,b)=>narrow(BigInt(a)-BigInt(b)),
  mul=(a,b)=>narrow(BigInt(a)*BigInt(b)), neg=a=>narrow(-BigInt(a));
function vector(x) {
  if (!Array.isArray(x) || x.length<1 || x.length>maxVars) throw new RangeError("invalid variable vector");
  return Array.from(x, integer);
}
function graph(nodes,n) {
  if (!Array.isArray(nodes) || nodes.length<1 || nodes.length>maxNodes) throw new RangeError("invalid graph size");
  return Array.from(nodes,(row,i)=>{
    if(!Array.isArray(row)||row.length!==3) throw new RangeError("invalid node");
    const [op,a,b]=Array.from(row,integer);
    if (op<0 || op>5 || (op===0 && b!==0) ||
        (op===1 && (a<0 || a>=n || b!==0)) ||
        (op>=2 && (a<0 || a>=i || (op===5 ? b!==0 : b<0 || b>=i))))
      throw new RangeError("invalid opcode or forward reference");
    return [op,a,b];
  });
}
function primal(op,a,b) {
  return op===2?add(a,b):op===3?sub(a,b):op===4?mul(a,b):neg(a);
}
export function exactGraphForward(nodes,inputs) {
  const x=vector(inputs), g=graph(nodes,x.length), values=[], gradients=[];
  for(const [op,a,b] of g) {
    if(op<2) {
      values.push(op===0?a:x[a]);
      gradients.push(x.map((_,j)=>Number(op===1 && a===j)));
      continue;
    }
    values.push(primal(op,values[a],values[b]));
    gradients.push(x.map((_,j)=>{
      const u=gradients[a][j];
      if(op===5) return neg(u);
      const v=gradients[b][j];
      return op===2?add(u,v):op===3?sub(u,v):add(mul(u,values[b]),mul(values[a],v));
    }));
  }
  return {values,gradients,value:values.at(-1),gradient:gradients.at(-1)};
}
export function exactGraphReverse(nodes,inputs) {
  const x=vector(inputs), g=graph(nodes,x.length), values=[];
  for(const [op,a,b] of g) values.push(op===0?a:op===1?x[a]:primal(op,values[a],values[b]));
  const adjoints=Array(g.length).fill(0), gradient=x.map(()=>0);
  adjoints[g.length-1]=1;
  for(let i=g.length-1;i>=0;i--){
    const [op,a,b]=g[i], d=adjoints[i];
    if(d===0 || op===0) continue;
    if(op===1) gradient[a]=add(gradient[a],d);
    else if(op===2){adjoints[a]=add(adjoints[a],d);adjoints[b]=add(adjoints[b],d);}
    else if(op===3){adjoints[a]=add(adjoints[a],d);adjoints[b]=sub(adjoints[b],d);}
    else if(op===4){adjoints[a]=add(adjoints[a],mul(d,values[b]));adjoints[b]=add(adjoints[b],mul(d,values[a]));}
    else adjoints[a]=sub(adjoints[a],d);
  }
  return {values,adjoints,value:values.at(-1),gradient};
}
function box(x) {
  if(!Array.isArray(x)||x.length<1||x.length>maxVars) throw new RangeError("invalid box");
  return Array.from(x,p=>{
    if(!Array.isArray(p)||p.length!==2) throw new RangeError("invalid interval");
    const [l,u]=Array.from(p,integer);
    if(l>u) throw new RangeError("reversed interval");
    return [l,u];
  });
}
function interval(op,a,b) {
  const [l,u]=a;
  if(op===5) return [neg(u),neg(l)];
  const [v,w]=b;
  if(op===2) return [add(l,v),add(u,w)];
  if(op===3) return [sub(l,w),sub(u,v)];
  const products=[mul(l,v),mul(l,w),mul(u,v),mul(u,w)];
  return [Math.min(...products),Math.max(...products)];
}
export function exactGraphIntervals(nodes,inputs) {
  const x=box(inputs),g=graph(nodes,x.length), intervals=[];
  for(const [op,a,b] of g) intervals.push(op===0?[a,a]:op===1?x[a].slice():interval(op,intervals[a],intervals[b]));
  return {intervals,interval:intervals.at(-1)};
}
export function exactGraphRootBracket(nodes,lo,hi) {
  const [[l,u]]=box([[lo,hi]]);
  const a=exactGraphIntervals(nodes,[[l,l]]).interval[0], b=exactGraphIntervals(nodes,[[u,u]]).interval[0];
  const [L,U]=exactGraphIntervals(nodes,[[l,u]]).interval;
  return {endpointValues:[a,b],bracket:a===0||b===0||(a<0&&b>0)||(a>0&&b<0),excluded:L>0||U<0,interval:[L,U]};
}
export function exactGraphIntegralBounds(nodes,partition) {
  if(!Array.isArray(partition)||partition.length<2||partition.length>129) throw new RangeError("invalid partition");
  const p=Array.from(partition,integer);
  let lo=0,hi=0;
  for(let i=1;i<p.length;i++){
    if(p[i]<=p[i-1]) throw new RangeError("partition must strictly increase");
    const w=sub(p[i],p[i-1]), [l,u]=exactGraphIntervals(nodes,[[p[i-1],p[i]]]).interval;
    lo=add(lo,mul(w,l));hi=add(hi,mul(w,u));
  }
  return [lo,hi];
}
