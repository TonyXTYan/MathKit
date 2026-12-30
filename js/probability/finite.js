import { solveLinear } from '../linear-algebra/dense.js';

const MAX_SUPPORT=4096, MAX_STATES=128, MAX_DRAWS=1_000_000, TOL=1e-12;
const RNG_MOD=4294967296, MIN_NORMAL=2**-1022;
function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite real numbers');
  return x;
}
function vector(a, limit=MAX_SUPPORT) {
  if (!Array.isArray(a) || !a.length || a.length>limit) throw new RangeError('Invalid vector length');
  return Array.from(a, finite);
}
function count(n,max=MAX_DRAWS) {
  if (!Number.isSafeInteger(n) || n<0 || n>max) throw new RangeError('Invalid count');
  return n;
}
function sum(a) { // Kahan, with checked arithmetic.
  let s=0,c=0;
  for (const x of a) { const y=finite(x-c),t=finite(s+y); c=finite((t-s)-y);s=t; }
  return s;
}
function normalize(w) {
  w=vector(w);
  if (w.some(x=>x<0)) throw new RangeError('Negative weight');
  const scale=Math.max(...w);
  if (scale===0) throw new RangeError('All weights are zero');
  const z=w.map(x=>x/scale),total=sum(z);
  const p=z.map(x=>x/total);
  if (p.some((x,i)=>x<MIN_NORMAL && w[i]>0)) throw new RangeError('Positive weight is under-resolved');
  return p;
}
function cdf(p) {
  // Monotone cumulative mass; zero-weight bins retain the previous edge.
  let s=0,c=0,previous=0,last=-1;
  p.forEach((x,i)=>{if(x>0) last=i;});
  return p.map((x,i)=>{
    if(i>=last) return 1;
    if(x===0) return previous;
    const y=x-c,t=s+y;c=(t-s)-y;s=t;
    previous=Math.max(previous,Math.min(1,s));
    return previous;
  });
}
function pmf(s,w) {
  s=vector(s);const p=normalize(w);
  if(s.length!==p.length || s.some((v,i)=>i>0 && !(v>s[i-1]))) throw new RangeError('Support must be strictly increasing, one weight per point');
  return [s,p];
}
export function finitePMF(s,w) { return pmf(s,w)[1]; }
export function finiteCDF(s,w) { return cdf(pmf(s,w)[1]); }
export function cdfAt(s,w,x) {
  const [xs,p]=pmf(s,w);x=finite(x);
  const i=xs.findIndex(v=>v>x);
  return i===0?0:i===-1?1:cdf(p)[i-1];
}
/** First positive-mass support point whose CDF is >=u; at 0 or 1, endpoints of positive support. */
export function quantile(s,w,u) {
  const [xs,p]=pmf(s,w);u=finite(u);
  if(u<0 || u>1) throw new RangeError('Expected quantile in [0,1]');
  if(u===0) return xs[p.findIndex(x=>x>0)];
  if(u===1) return xs[p.findLastIndex(x=>x>0)];
  return xs[cdf(p).findIndex(v=>v>=u)];
}
// Centre on a midpoint without overflowing the span. Keep the mean in
// local coordinates until after calculating variance; the public mean can
// round to an endpoint even when the variance is well resolved.
function midpoint(lo,hi) {
  const span=hi-lo;
  return Number.isFinite(span)?lo+span/2:lo/2+hi/2;
}
function checkedVariance(v,spread) {
  if (spread && v<MIN_NORMAL) throw new RangeError('Variance is under-resolved');
  return v;
}
export function finiteMoments(s,w) {
  const [xs,p]=pmf(s,w);
  const lo=xs[p.findIndex(q=>q>0)],hi=xs[p.findLastIndex(q=>q>0)];
  const origin=midpoint(lo,hi);
  const d=xs.map((x,i)=>p[i]===0?0:finite(x-origin));
  const shiftedMean=sum(d.map((x,i)=>x*p[i]));
  const variance=checkedVariance(sum(d.map((x,i)=>p[i]===0?0:
    finite((Math.sqrt(p[i])*finite(x-shiftedMean))**2))),lo!==hi);
  // Direct expectation avoids cancellation when the true mean is near zero
  // relative to the centre (e.g. one very rare distant atom).
  return {mean:sum(xs.map((x,i)=>x*p[i])),variance};
}
export function sampleStatistics(values) {
  values=vector(values,MAX_DRAWS);
  const n=values.length;
  let lo=values[0],hi=values[0];
  for(const x of values) {lo=Math.min(lo,x);hi=Math.max(hi,x);}
  const origin=midpoint(lo,hi);
  const d=values.map(x=>finite(x-origin));
  const shiftedMean=sum(d.map(x=>x/n));
  const mean=finite(origin+shiftedMean);
  const scale=n===1?0:1/Math.sqrt(n-1);
  const variance=n===1?null:checkedVariance(sum(d.map(x=>
    finite((scale*finite(x-shiftedMean))**2))),lo!==hi);
  return {count:n,mean,variance,standardError:variance===null?null:Math.sqrt(variance)/Math.sqrt(n)};
}
function seed32(seed) { return count(seed,RNG_MOD-1); }
/** Teaching reference LCG; exact 32-bit modular arithmetic, not cryptographic. */
export function nextSeed(seed) { return (Math.imul(1664525,seed32(seed))+1013904223)>>>0; }
function sampleIndex(edges,u) {
  let lo=0,hi=edges.length;
  while(lo<hi) {const m=(lo+hi)>>1;if(edges[m]>u) hi=m;else lo=m+1;}
  return lo;
}
export function seededSamples(s,w,seed,n) {
  const [xs,p]=pmf(s,w),edges=cdf(p);
  seed=seed32(seed);n=count(n);
  const values=[];
  for(let i=0;i<n;i++) {seed=nextSeed(seed);values.push(xs[sampleIndex(edges,seed/RNG_MOD)]);}
  return {values,seed};
}
/** Binomial finite support, probabilities constructed from the mode outwards. */
export function binomialPMF(n,p) {
  n=count(n,512);p=finite(p);
  if(p<0||p>1) throw new RangeError('Expected probability in [0,1]');
  const support=Array.from({length:n+1},(_,i)=>i),w=Array(n+1).fill(0);
  if(p===0||p===1) {w[p===0?0:n]=1;return {support,probabilities:w};}
  const mode=Math.min(n,Math.floor((n+1)*p));w[mode]=1;
  for(let i=mode;i>0;i--) w[i-1]=finite(w[i]*(i/(n-i+1))*((1-p)/p));
  for(let i=mode;i<n;i++) w[i+1]=finite(w[i]*((n-i)/(i+1))*(p/(1-p)));
  if(w.some(x=>x===0)) throw new RangeError('Positive binomial probability underflows');
  return {support,probabilities:normalize(w)};
}
function probability(a,n) {
  a=vector(a,MAX_STATES);
  if(a.length!==n||a.some(x=>x<0||x>1)||Math.abs(sum(a)-1)>TOL)
    throw new RangeError('Expected a normalized probability vector');
  return normalize(a);
}
function matrix(P) {
  if(!Array.isArray(P)||!P.length||P.length>MAX_STATES) throw new RangeError('Invalid transition matrix size');
  return Array.from(P,row=>probability(row,P.length));
}
function step(P,p) { return normalize(p.map((_,j)=>sum(p.map((v,i)=>v*P[i][j])))); }
export function markovStep(P,p) {P=matrix(P);return step(P,probability(p,P.length));}
export function markovPropagate(P,p,n) {
  P=matrix(P);p=probability(p,P.length);n=count(n,10000);
  if(n*P.length*P.length>20_000_000) throw new RangeError('Propagation work limit exceeded');
  for(let k=0;k<n;k++) p=step(P,p);
  return p;
}
function state(i,n) {return count(i,n-1);}
export function markovPath(P,start,seed,n) {
  P=matrix(P);start=state(start,P.length);seed=seed32(seed);n=count(n);
  const edges=P.map(cdf),states=[start];
  for(let k=0;k<n;k++){seed=nextSeed(seed);start=sampleIndex(edges[start],seed/RNG_MOD);states.push(start);}
  return {states,seed};
}
function distances(P,start,reverse=false) {
  const d=Array(P.length).fill(-1),queue=[start];d[start]=0;
  for(let i=0;i<queue.length;i++) {
    const u=queue[i];
    for(let v=0;v<P.length;v++) if(d[v]<0 && (reverse?P[v][u]:P[u][v])>0) {d[v]=d[u]+1;queue.push(v);}
  }
  return d;
}
function gcd(a,b) {while(b){[a,b]=[b,a%b];}return Math.abs(a);}
function classify(P) {
  const d=distances(P,0);
  if(d.includes(-1)||distances(P,0,true).includes(-1)) return {irreducible:false,period:null,aperiodic:null};
  let period=0;
  for(let i=0;i<P.length;i++) for(let j=0;j<P.length;j++) if(P[i][j]>0) period=gcd(period,Math.abs(d[i]+1-d[j]));
  return {irreducible:true,period,aperiodic:period===1};
}
export function classifyMarkov(P) {return classify(matrix(P));}
function offDiagonal(P,i) {return sum(P[i].filter((_,j)=>j!==i));}
/** Unique stationary distribution for an irreducible finite chain, even if periodic. */
export function stationaryDistribution(P) {
  P=matrix(P);const n=P.length;
  if(!classify(P).irreducible) throw new RangeError('Stationary solver requires an irreducible chain');
  const A=P.map((_,i)=>P.map((__,j)=>i===j?-offDiagonal(P,i):P[j][i]));
  A[n-1]=Array(n).fill(1);
  const b=Array(n).fill(0);b[n-1]=1;
  const raw=solveLinear(A,b);
  if(raw.some(x=>!(x>0)||x>1+TOL)) throw new RangeError('Unresolved stationary solution');
  const p=normalize(raw);
  if(step(P,p).some((x,i)=>Math.abs(x-p[i])>1e-10)) throw new RangeError('Unresolved stationary residual');
  return p;
}
/** Expected first hit of target: 0 at target, null if infinite, or a checked finite solve. */
export function hittingTimes(P,target) {
  P=matrix(P);const n=P.length;target=state(target,n);
  const reachable=distances(P,target,true).map(d=>d>=0);
  // A path reaching a state with no path to target before first hit yields positive non-hitting probability.
  const bad=reachable.map(x=>!x);
  let changed=true;
  while(changed){changed=false;for(let i=0;i<n;i++)if(i!==target&&!bad[i]&&P[i].some((x,j)=>x>0&&bad[j])){bad[i]=true;changed=true;}}
  const good=Array.from({length:n},(_,i)=>i).filter(i=>i!==target&&!bad[i]),out=Array(n).fill(null);out[target]=0;
  if(!good.length)return out;
  const A=good.map(i=>good.map(j=>i===j?offDiagonal(P,i):-P[i][j]));
  const h=solveLinear(A,good.map(()=>1));
  if(h.some(x=>x<1-TOL)) throw new RangeError('Unresolved hitting-time solution');
  good.forEach((i,k)=>{out[i]=Math.max(1,h[k]);});
  for(const i of good) {
    const terms=P[i].map((p,j)=>p===0||i===j?0:finite(p*finite(out[i]-out[j])));
    if(Math.abs(sum(terms)-1)>1e-8*Math.max(1,sum(terms.map(Math.abs)))) throw new RangeError('Unresolved hitting-time residual');
  }
  return out;
}
