// Bounded continuous uniform and exact finite-sum comparison for LLN/CLT demonstrations.
import {openUniform,normalLaw} from './continuous.js';
const DEN=8589934592, MOD=4294967296, SPLIT=134217729;
function integer(x,lo,hi){if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('bounded integer');return x===0?0:x;}
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('bounded real');return x===0?0:x;}
function coordinate(x){x=real(x,-1e90,1e90);if(x!==0&&Math.abs(x)<1e-90)throw new RangeError('coordinate scale unresolved');return x;}
function twoSum(a,b){const s=a+b,z=s-a;return [s,(a-(s-z))+(b-z)];}
function twoProd(a,b){const p=a*b,ca=SPLIT*a,cb=SPLIT*b,ah=ca-(ca-a),al=a-ah,bh=cb-(cb-b),bl=b-bh;return [p,((ah*bh-p)+ah*bl+al*bh)+al*bl];}
function expansion(xs){let e=[];for(const x of xs){let q=x,f=[];for(const v of e){const [s,r]=twoSum(q,v);if(r!==0)f.push(r);q=s;}if(q!==0)f.push(q);e=f;}return e.reduce((s,x)=>s+x,0);}
function weighted(a,b,p){const [q,qe]=twoSum(1,-p);return expansion([...twoProd(a,q),...twoProd(a,qe),...twoProd(b,p)]);}
function bounds(a,b){a=coordinate(a);b=coordinate(b);const width=b-a;if(!(width>=1e-90))throw new RangeError('interval width unresolved');return [a,b,width];}
/** PDF convention [a,b), exact support CDF, numeric quantile with realized-interior diagnostic. */
export function affineUniformLaw(a,b,x,p){
 [a,b]=bounds(a,b);const width=b-a;x=coordinate(x);p=real(p,0,1);
 if(p!==0&&p<1e-90)throw new RangeError('probability scale unresolved');
 const inside=a<x&&x<b,left=inside?(x-a)/width:0,right=inside?(b-x)/width:0;
 const cdf=x<=a?0:x>=b?1:left<=right?left:1-right;
 const survival=x<=a?1:x>=b?0:left<=right?1-left:right;
 const q=p===0?a:p===1?b:weighted(a,b,p);
 if(q<a||q>b)throw new RangeError('quantile outside interval');
 return {pdf:a<=x&&x<b?1/width:0,cdf,survival,mean:weighted(a,b,.5),variance:(width*width)/12,quantile:q,quantileInteriorResolved:p===0||p===1||a<q&&q<b,cdfEndpointRounded:inside&&(cdf===0||cdf===1),survivalEndpointRounded:inside&&(survival===0||survival===1)};
}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b];}return a;}
function frac(a,b){if(b<=0n)throw new Error('denominator');const g=gcd(a,b);return [a/g,b/g];}
function show([a,b]){return [String(a),String(b)];}
function num([a,b]){return Number(a)/Number(b);}
function factorial(n){let f=1n;for(let k=2;k<=n;k++)f*=BigInt(k);return f;}
function choose(n,k){let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c;}
function sumPower(n,m,d,power){let acc=0n;for(let k=0;k<=n;k++){const u=BigInt(m-k*d);if(u>0n)acc+=(k%2?-1n:1n)*choose(n,k)*u**BigInt(power);}return acc;}
// Mean threshold x=m/d; internal denominator ≤128 for two-sided tail calculation.
function exactMean(n,m,d){
 if(m<=0)return {cdf:[0n,1n],survival:[1n,1n],pdf:n===1&&m===0?[1n,1n]:[0n,1n]};
 if(m>=d)return {cdf:[1n,1n],survival:[0n,1n],pdf:[0n,1n]};
 const scale=BigInt(d),den=factorial(n)*scale**BigInt(n);
 const c=sumPower(n,n*m,d,n),density=n===1?[1n,1n]:frac(BigInt(n)*sumPower(n,n*m,d,n-1),factorial(n-1)*scale**BigInt(n-1));
 if(c<0n||c>den||density[0]<0n)throw new Error('exact distribution certificate');
 return {cdf:frac(c,den),survival:frac(den-c,den),pdf:density};
}
function record(r){return {cdf:num(r.cdf),survival:num(r.survival),pdf:num(r.pdf),cdfExact:show(r.cdf),survivalExact:show(r.survival),pdfExact:show(r.pdf)};}
function threshold(m,d){d=integer(d,1,64);m=integer(m,0,d);return [m,d];}
function normalApprox(n,m,d){const z=(2*m-d)/d*Math.sqrt(3*n);return {z,cdf:Math.abs(z)<=38?normalLaw(z).cdf:null,survival:Math.abs(z)<=38?normalLaw(z).survival:null};}
/** Exact Irwin–Hall scaled density/CDF of the mean of n ideal IID U(0,1). */
export function uniformMeanLaw(n,m,d){
 n=integer(n,1,10);[m,d]=threshold(m,d);
 const r=exactMean(n,m,d);return {...record(r),meanExact:['1','2'],varianceExact:show(frac(1n,BigInt(12*n))),normal:normalApprox(n,m,d)};
}
function modeCheck(mode){if(mode!=='fresh'&&mode!=='copied')throw new RangeError('sample mode');return mode;}
/** Chebyshev inequality for ideal independent uniforms, or perfectly dependent copies. */
export function uniformMeanTail(n,m,d,mode='fresh'){
 n=integer(n,1,4096);[m,d]=threshold(m,d);if(m===0)throw new RangeError('positive tolerance required');mode=modeCheck(mode);
 const effective=mode==='fresh'?n:1,top=BigInt(d*d),bottom=BigInt(12*effective*m*m);
 const bound=top<bottom?frac(top,bottom):[1n,1n];let exact=null;
 if(2*m>=d)exact=[0n,1n];else if(effective<=10){const r=exactMean(effective,d-2*m,2*d).cdf;exact=frac(2n*r[0],r[1]);}
 return {varianceExact:show(frac(1n,BigInt(12*effective))),chebyshevBound:num(bound),chebyshevExact:show(bound),tail:exact===null?null:num(exact),tailExact:exact===null?null:show(exact)};
}
function draw(seed){const u=openUniform(seed),numerator=2*u.seed+1;if(u.value*DEN!==numerator)throw new Error('midpoint correspondence');return [numerator,u.seed];}
/** Prefix sample means with exact midpoint-grid numerator/denominator and split replay. */
export function seededUniformTrace(seed,n){
 seed=integer(seed,0,MOD-1);n=integer(n,0,4096);let running=0;const numerators=[],prefixNumerators=[],prefixMeans=[];
 for(let k=1;k<=n;k++){let u;[u,seed]=draw(seed);running+=u;numerators.push(u);prefixNumerators.push(running);prefixMeans.push(running/(k*DEN));}
 return {seed,numerators,denominator:DEN,prefixNumerators,prefixMeans};
}
/** Empirical CDF of sample means at rational threshold; no probabilistic PRNG guarantee. */
export function uniformMeanExperiment(seed,n,repetitions,m,d,mode='fresh'){
 seed=integer(seed,0,MOD-1);n=integer(n,1,512);repetitions=integer(repetitions,1,4096);[m,d]=threshold(m,d);mode=modeCheck(mode);if(n*repetitions>16384)throw new RangeError('draw budget');
 const denominator=n*DEN,meanNumerators=[],standardized=[],effective=mode==='fresh'?n:1;let hits=0;
 for(let j=0;j<repetitions;j++){
  let s=0;
  if(mode==='copied'){let u;[u,seed]=draw(seed);s=n*u;}
  else for(let k=0;k<n;k++){let u;[u,seed]=draw(seed);s+=u;}
  if(s*d<=m*denominator)hits++;
  meanNumerators.push(s);standardized.push(((s-denominator/2)/denominator)*Math.sqrt(12*n));
 }
 const empiricalCdf=hits/repetitions,mcSE=Math.sqrt(empiricalCdf*(1-empiricalCdf)/repetitions);
 const exact=effective<=10?exactMean(effective,m,d).cdf:null;
 return {seed,draws:effective*repetitions,mode,meanNumerators,denominator,standardized,hits,empiricalCdf,mcSE,idealVariance:1/(12*effective),idealCdf:exact===null?null:num(exact),idealCdfExact:exact===null?null:show(exact),normal:mode==='fresh'?normalApprox(n,m,d):null};
}
