// Exact finite weighted partitions; all positive integer weights.
const SIZE=128, TIMES=32, BOUND=1e6;
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError("invalid exact integer");return x===0?0:x;}
function row(a,n,lo,hi){if(!Array.isArray(a)||a.length!==n)throw new RangeError("invalid row shape");return Array.from(a,x=>integer(x,lo,hi));}
function weights(w){if(!Array.isArray(w)||w.length<1||w.length>SIZE)throw new RangeError("invalid outcome count");return row(w,w.length,1,BOUND);}
function gcd(a,b){a=Math.abs(a);while(b){[a,b]=[b,a%b];}return a;}
function fraction(p,q){const g=gcd(p,q);return [p/g,q/g];}
// Max numerator 128*10^6*10^6 = 1.28e14 < 2^53. No cross products needed.
function mean(w,v){return fraction(w.reduce((s,x,i)=>s+x*v[i],0),w.reduce((s,x)=>s+x,0));}
function conditional(w,v,p){const m=Array(w.length).fill(0),s=m.slice();for(let i=0;i<w.length;i++){m[p[i]]+=w[i];s[p[i]]+=w[i]*v[i];}return p.map(j=>fraction(s[j],m[j]));}
export function finiteConditionalMeanExact(w,v,p){w=weights(w);v=row(v,w.length,-BOUND,BOUND);p=row(p,w.length,0,w.length-1);return conditional(w,v,p);}
function measurable(p,v){const seen=new Map();for(let i=0;i<p.length;i++){if(seen.has(p[i])&&seen.get(p[i])!==v[i])return false;seen.set(p[i],v[i]);}return true;}
function certificates(w,P,X,refining){const adapted=X.every((v,t)=>measurable(P[t],v));const nextMeans=[];for(let t=0;t<X.length-1;t++)nextMeans.push(conditional(w,X[t+1],P[t]));return {adapted,martingale:refining&&adapted&&nextMeans.every((v,t)=>v.every(([n,d],i)=>d===1&&n===X[t][i])),nextMeans};}
export function finiteFiltrationCertificate(w,partitions,values,stops){
  w=weights(w);const n=w.length;
  if(!Array.isArray(partitions)||partitions.length<1||partitions.length>TIMES||!Array.isArray(values)||values.length!==partitions.length)throw new RangeError("invalid process shape");
  const T=partitions.length,P=Array.from(partitions,p=>row(p,n,0,n-1)),X=Array.from(values,v=>row(v,n,-BOUND,BOUND)),tau=row(stops,n,0,T-1);
  const refining=P.every((p,t)=>t===0||measurable(p,P[t-1]));
  const eventMeasurable=P.every((p,t)=>measurable(p,tau.map(s=>s<=t)));
  const original=certificates(w,P,X,refining);
  const stopped=X.map((_,t)=>tau.map((s,i)=>X[Math.min(s,t)][i]));
  const result=certificates(w,P,stopped,refining);
  return {refining,adapted:original.adapted,martingale:original.martingale,stoppingTime:refining&&eventMeasurable,nextMeans:original.nextMeans,stopped,stoppedAdapted:result.adapted,stoppedMartingale:result.martingale,initialExpectation:mean(w,X[0]),terminalExpectation:mean(w,X[T-1]),stoppedExpectation:mean(w,stopped[T-1])};
}

// Numeric distribution references; explicit support, stable CDF and log tails.
function real(x,lo,hi){if(typeof x!=='number'||!Number.isFinite(x)||x<lo||x>hi)throw new RangeError("invalid real parameter");return x===0?0:x;}
function nonTiny(x){if(x!==0&&Math.abs(x)<1e-100)throw new RangeError("outside supported scale");return x;}
function expRate(r){return real(r,1e-100,1e100);}
export function exponentialDistributionReference(rate,x){
  rate=expRate(rate);x=nonTiny(real(x,-1e100,1e100));const mean=1/rate,variance=mean*mean;
  if(x<0)return {pdf:0,cdf:0,survival:1,logPdf:null,logSurvival:0,mean,variance};
  const z=rate*x,logPdf=Math.log(rate)-z,survival=Math.exp(-z),pdf=survival>=2.2250738585072014e-308?rate*survival:Math.exp(logPdf);
  return {pdf,cdf:z===0?0:-Math.expm1(-z),survival,logPdf,logSurvival:z===0?0:-z,mean,variance};
}
export function exponentialQuantileReference(rate,u){
  rate=expRate(rate);u=nonTiny(real(u,0,1));if(u===1)throw new RangeError("finite quantile requires u<1");return u===0?0:-Math.log1p(-u)/rate;
}
// Geometric number of failures before first success, support k=0,1,... .
export function geometricDistributionReference(p,k){
  p=real(p,1e-100,1);k=integer(k,0,1e6);const q=1-p,mean=q/p,variance=(q/p)/p;
  if(p===1)return {pmf:k===0?1:0,cdf:1,survival:0,logPmf:k===0?0:null,logSurvival:null,mean,variance};
  const lq=Math.log1p(-p),ls=(k+1)*lq,lp=Math.log(p)+k*lq;
  const factor=Math.exp(k*lq);
  return {pmf:factor>=2.2250738585072014e-308?p*factor:Math.exp(lp),cdf:-Math.expm1(ls),survival:Math.exp(ls),logPmf:lp,logSurvival:ls,mean,variance};
}
