// Exact finite measures on the complete atom sigma algebra.
const MAX=1000000n;
function bounded(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return BigInt(x);}
function vec(v,n,signed=false){if(!Array.isArray(v)||v.length!==n)throw new RangeError('matching atom vector');return Array.from(v,x=>bounded(x,signed?-Number(MAX):0,Number(MAX)));}
function measure(v){if(!Array.isArray(v)||v.length<1||v.length>64)throw new RangeError('1–64 atoms');return vec(v,v.length);}
function gcd(a,b){if(a<0n)a=-a;while(b!==0n){const r=a%b;a=b;b=r;}return a;}
function q(a,b=1n){if(b<=0n)throw new RangeError('positive denominator');const g=gcd(a,b);return [String(a/g),String(b/g)];}
const sum=x=>x.reduce((a,b)=>a+b,0n);
const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
function witness(mu,nu){const i=mu.findIndex((x,j)=>x===0n&&nu[j]>0n);return i<0?null:i;}
function density(mu,nu){return mu.map((x,i)=>x===0n?null:q(nu[i],x));}
export function finiteRadonNikodym(mu,nu,f){
 mu=measure(mu);nu=vec(nu,mu.length);f=vec(f,mu.length,true);
 const ac=nu.map((x,i)=>mu[i]>0n?x:0n),sing=nu.map((x,i)=>mu[i]===0n?x:0n),d=density(mu,nu),w=witness(mu,nu);
 const total=dot(nu,f),acIntegral=dot(ac,f),singIntegral=dot(sing,f);
 // Evaluate the density transfer independently as exact products of reduced rational terms.
 const transferred=sum(d.map((r,i)=>{
  if(r===null)return 0n;const a=BigInt(r[0])*mu[i]*f[i],b=BigInt(r[1]);
  if(a%b!==0n)throw new Error('density transfer unresolved');return a/b;
 }));
 if(total!==acIntegral+singIntegral||transferred!==acIntegral||nu.some((v,i)=>v!==ac[i]+sing[i]))throw new Error('decomposition certificate failure');
 return {dimension:mu.length,muTotal:String(sum(mu)),nuTotal:String(sum(nu)),acMasses:ac.map(String),singularMasses:sing.map(String),
  acTotal:String(sum(ac)),singularTotal:String(sum(sing)),density:d,absolutelyContinuous:w===null,absoluteContinuityWitness:w,
  mutuallySingular:ac.every(x=>x===0n),singularSupport:sing.flatMap((v,i)=>v>0n?[i]:[]),muNullAtoms:mu.flatMap((v,i)=>v===0n?[i]:[]),
  integral:String(total),acIntegral:String(acIntegral),singularIntegral:String(singIntegral),densityIntegral:String(transferred),certificateValid:true};
}
export function finiteDensityChain(mu,nu,rho){
 mu=measure(mu);nu=vec(nu,mu.length);rho=vec(rho,mu.length);
 const wn=witness(mu,nu),wr=witness(nu,rho);
 if(wn!==null||wr!==null)return {dimension:mu.length,status:'hypotheses-fail',nuNotDominatedByMu:wn,rhoNotDominatedByNu:wr,certificateValid:false};
 const a=density(mu,nu),b=density(nu,rho),c=density(mu,rho),zeroExtended=[];
 const product=a.map((r,i)=>{
  if(r===null)return null;
  if(b[i]===null){zeroExtended.push(i);return q(0n);}
  return q(BigInt(r[0])*BigInt(b[i][0]),BigInt(r[1])*BigInt(b[i][1]));
 });
 if(product.some((r,i)=>r===null?c[i]!==null: c[i]===null||r[0]!==c[i][0]||r[1]!==c[i][1]))throw new Error('chain certificate failure');
 return {dimension:mu.length,status:'verified',nuNotDominatedByMu:null,rhoNotDominatedByNu:null,nuOverMu:a,rhoOverNu:b,rhoOverMu:c,product,zeroExtended,certificateValid:true};
}
// Analytic f_n(x)=n 1_(0,1/n)(x), Lebesgue measure on [0,1].
export function shrinkingIntervalSpike(n,xNumerator,xDenominator,epsilonNumerator,epsilonDenominator,blocks){
 const nn=bounded(n,1,1000000),xp=bounded(xNumerator,0,1000000),xd=bounded(xDenominator,1,1000000),ep=bounded(epsilonNumerator,1,1000000),ed=bounded(epsilonDenominator,1,1000000),bb=bounded(blocks,1,20);
 if(xp>xd)throw new RangeError('point outside [0,1]');
 const value=xp>0n&&nn*xp<xd?nn:0n;
 const threshold=nn*ed>ep;
 const witnessN=xp===0n?1n:(xd+xp-1n)/xp;
 // Disjoint dyadic intervals (2^(-j-1),2^(-j)) under f_(2^j)
 const intervals=Array.from({length:Number(bb)},(_,j)=>({order:String(1n<<BigInt(j)),left:q(1n,1n<<BigInt(j+1)),right:q(1n,1n<<BigInt(j)),integralLowerBound:q(1n,2n)}));
 return {order:Number(nn),point:q(xp,xd),epsilon:q(ep,ed),value:String(value),supportMeasure:q(1n,nn),strictSuperlevelMeasure:threshold?q(1n,nn):q(0n),
 integral:q(1n),l1Norm:q(1n),l2NormSquared:q(nn),essentialSupremum:String(nn),pointwiseZeroFrom:String(witnessN),pointwiseLimit:'0',
 dyadicIntervals:intervals,dominatorIntegralLowerBound:q(bb,2n),certificateValid:true};
}
