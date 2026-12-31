// Bounded exact integer-weight Markov decomposition. Explicit #101 RREF reuse.
import {exactLinearSystem} from '../linear-algebra/exact.js';
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded nonnegative integer');return x;}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function rat(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw new RangeError('zero rational denominator');if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const Q0=()=>rat(0),Q1=()=>rat(1),add=([a,b],[c,d])=>rat(a*d+b*c,b*d),mul=([a,b],[c,d])=>rat(a*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),eq=([a,b],[c,d])=>a===c&&b===d,positive=a=>a[0]>0n,nonnegative=a=>a[0]>=0n,text=([a,b])=>b===1n?String(a):a+'/'+b;
function parse(s){const a=s.split('/');return rat(BigInt(a[0]),a.length===1?1n:BigInt(a[1]));}
function total(a){return a.reduce(add,Q0());}
function intTotal(a){return a.reduce((s,v)=>s+v,0);}
function read(weights,initial){
 if(!Array.isArray(weights))throw new RangeError('matrix shape');const n=integer(weights.length,1,6),W=Array.from(weights,r=>{if(!Array.isArray(r)||r.length!==n)throw new RangeError('square matrix shape');return Array.from(r,x=>integer(x,0,16));});
 const sums=W.map(intTotal);if(sums.some(s=>s===0))throw new RangeError('zero transition row');
 if(initial===undefined)initial=Array(n).fill(1);
 if(!Array.isArray(initial)||initial.length!==n)throw new RangeError('initial shape');const mu=Array.from(initial,x=>integer(x,0,16)),muSum=intTotal(mu);if(muSum===0)throw new RangeError('zero initial weight');
 return {n,W,sums,muSum,mu:mu.map(v=>rat(v,muSum)),P:W.map((r,i)=>r.map(v=>rat(v,sums[i])))};
}
function topology(W){
 const n=W.length,reach=W.map((r,i)=>r.map((w,j)=>i===j||w>0));
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)reach[i][j]=reach[i][j]||(reach[i][k]&&reach[k][j]);
 const paths=[];
 for(let i=0;i<n;i++){
  const row=Array(n).fill(null),queue=[i];row[i]=[i];for(let h=0;h<queue.length;h++){const u=queue[h];for(let v=0;v<n;v++)if(W[u][v]>0&&row[v]===null){row[v]=[...row[u],v];queue.push(v);}}
  if(row.some((p,j)=>(p!==null)!==reach[i][j]))throw new Error('reachability witness mismatch');paths.push(row);
 }
 const seen=new Set(),classes=[];
 for(let i=0;i<n;i++)if(!seen.has(i)){
  const states=Array.from({length:n},(_,j)=>j).filter(j=>reach[i][j]&&reach[j][i]);states.forEach(j=>seen.add(j));const set=new Set(states),closed=states.every(u=>W[u].every((w,v)=>w===0||set.has(v)));
  let period=null;if(closed){let d=0n;for(const u of states)for(const v of states)if(W[u][v]>0)d=gcd(d,BigInt(paths[i][u].length+1-paths[i][v].length));period=Number(d);if(period<1)throw new Error('period certificate');}
  classes.push({states,closed,period});
 }
 return {reachability:reach,paths,classes,closedClassIndices:classes.map((c,i)=>c.closed?i:-1).filter(i=>i>=0),transientStates:classes.filter(c=>!c.closed).flatMap(c=>c.states).sort((a,b)=>a-b)};
}
function stationary(P,v){return v.every(nonnegative)&&eq(total(v),Q1())&&v.every((x,j)=>eq(x,total(v.map((w,i)=>mul(w,P[i][j])))));}
function unique(A,b){const s=exactLinearSystem(A,b);if(s.rank!==A.length||s.particular===null||s.kernel.length!==0)throw new Error('exact system not uniquely soluble');return s.particular.map(parse);}
export function reducibleMarkov(weights,initialWeights){
 const {n,W,sums,mu,P}=read(weights,initialWeights),top=topology(W),closed=top.closedClassIndices.map(i=>top.classes[i]),tr=top.transientStates,C=closed.length;let solveCount=0;
 const stationaryBasis=closed.map(({states})=>{
  const m=states.length,A=states.map((i,r)=>states.map(j=>r===m-1?sums[j]:W[j][i]-(i===j?sums[i]:0))),b=states.map((_,i)=>+(i===m-1)),v=unique(A,b);solveCount++;
  const pi=Array.from({length:n},Q0);states.forEach((i,k)=>pi[i]=mul(rat(sums[i]),v[k]));
  if(!stationary(P,pi)||states.some(i=>!positive(pi[i])))throw new Error('stationary certificate failed');return pi;
 });
 const H=Array.from({length:n},()=>Array.from({length:C},Q0)),time=Array.from({length:n},Q0);
 closed.forEach(({states},j)=>states.forEach(i=>H[i][j]=Q1()));
 if(tr.length){
  const A=tr.map(i=>tr.map(j=>(i===j?sums[i]:0)-W[i][j]));
  for(let c=0;c<C;c++){const rhs=tr.map(i=>intTotal(closed[c].states.map(j=>W[i][j]))),x=unique(A,rhs);solveCount++;tr.forEach((i,k)=>H[i][c]=x[k]);}
  const x=unique(A,tr.map(i=>sums[i]));solveCount++;tr.forEach((i,k)=>time[i]=x[k]);
 }
 if(!H.every(row=>row.every(nonnegative)&&eq(total(row),Q1())))throw new Error('absorption mass certificate failed');
 for(let i=0;i<n;i++)for(let c=0;c<C;c++){if(!eq(mul(rat(sums[i]),H[i][c]),total(W[i].map((w,j)=>mul(rat(w),H[j][c])))))throw new Error('absorption harmonic certificate failed');if(positive(H[i][c])!==top.reachability[i][closed[c].states[0]])throw new Error('absorption reachability certificate failed');}
 if(!time.every(nonnegative)||closed.some(({states})=>states.some(i=>!eq(time[i],Q0()))))throw new Error('hitting time boundary certificate failed');
 for(const i of tr)if(!eq(sub(mul(rat(sums[i]),time[i]),total(W[i].map((w,j)=>mul(rat(w),time[j])))),rat(sums[i])))throw new Error('hitting time residual certificate failed');
 const alpha=Array.from({length:C},(_,c)=>total(mu.map((v,i)=>mul(v,H[i][c])))),mixture=Array.from({length:n},(_,i)=>total(alpha.map((a,c)=>mul(a,stationaryBasis[c][i]))));
 if(!alpha.every(nonnegative)||!eq(total(alpha),Q1())||!stationary(P,mixture))throw new Error('stationary mixture certificate failed');
 return {...top,transition:P.map(r=>r.map(text)),initialDistribution:mu.map(text),stationaryBasis:stationaryBasis.map(r=>r.map(text)),absorption:H.map(r=>r.map(text)),expectedStepsToClosed:time.map(text),classWeights:alpha.map(text),stationaryMixture:mixture.map(text),pointwiseConvergenceGuaranteed:closed.every(({period},c)=>!positive(alpha[c])||period===1),solveCount,certificateValid:true};
}
export function absorbingWalk(states,left,right,start){
 states=integer(states,2,6);left=integer(left,1,16);right=integer(right,1,16);start=integer(start,0,states-1);
 const W=Array.from({length:states},()=>Array(states).fill(0));W[0][0]=1;W[states-1][states-1]=1;for(let i=1;i<states-1;i++){W[i][i-1]=left;W[i][i+1]=right;}
 return reducibleMarkov(W,Array.from({length:states},(_,i)=>+(i===start)));
}

export function exactMarkovPrefix(weights,initialWeights,steps){
 const {n,P,mu,sums,muSum}=read(weights,initialWeights);steps=integer(steps,1,8);
 let L=1n;for(const s of sums)L=L*BigInt(s)/gcd(L,BigInt(s));
 if(BigInt(muSum)*L**BigInt(steps)*BigInt(steps)>2n**110n)throw new RangeError('exact prefix rational capacity');
 const states=[mu];for(let k=0;k<steps;k++){const prev=states[k],u=Array.from({length:n},(_,j)=>total(prev.map((v,i)=>mul(v,P[i][j]))));if(!u.every(nonnegative)||!eq(total(u),Q1()))throw new Error('prefix mass certificate failed');states.push(u);}
 const mean=rows=>Array.from({length:n},(_,j)=>mul(total(rows.map(r=>r[j])),rat(1,rows.length))).map(text);
 return {distributions:states.map(r=>r.map(text)),cesaroAverage:mean(states.slice(0,-1)),postStepAverage:mean(states.slice(1)),steps,commonRowDenominator:String(L),certificateValid:true};
}
