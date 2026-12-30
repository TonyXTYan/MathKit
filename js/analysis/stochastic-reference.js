// All supplied increments/payoffs/weights use common dyadic ticks (1 tick = 1/1024).
const S=1024,MIN_NORMAL=2.2250738585072014e-308;
function int(x,l,u){if(!Number.isSafeInteger(x)||x<l||x>u)throw new RangeError("invalid integer tick or size");return x===0?0:x;}
function vec(v,max,l,u){if(!Array.isArray(v)||v.length<1||v.length>max)throw new RangeError("invalid vector size");return Array.from(v,x=>int(x,l,u));}
function coarse(v,b){b=int(b,1,v.length);if(v.length%b!==0)throw new RangeError("block must divide path length");const out=[];for(let i=0;i<v.length;i+=b){let s=0;for(let j=i;j<i+b;j++)s+=v[j];out.push(s);}return out;}
function trace(v){let w=0,q=0,l=0,r=0;const path=[0];for(const d of v){l+=w*d;q+=d*d;w+=d;r+=w*d;path.push(w);}return {increments:v.slice(),path,quadraticVariation:q,leftIntegral:l,rightIntegral:r,twiceMidpointIntegral:l+r};}
// Values returned in integer ticks (integrals/QV in tick²).
export function dyadicIncrementCertificate(increments,block){const x=vec(increments,4096,-8192,8192),y=coarse(x,block);return {fine:trace(x),coarse:trace(y)};}
function factor(mu,sigma,dt,dw,milstein){
  const m=BigInt(mu),s=BigInt(sigma),t=BigInt(dt),d=BigInt(dw),B=1024n,B2=B*B;
  const a=B2+m*t+s*d;
  return milstein?Number(2n*B2*a+s*s*(d*d-t*B))/Number(2n*B2*B2):Number(a)/Number(B2);
}
function state(x,f){if(x===0||f===0)return 0;const y=x*f;if(!Number.isFinite(y)||Math.abs(y)<MIN_NORMAL)throw new RangeError("nonzero step leaves normal finite range");return y;}
function integrate(x,m,s,dt,v){let em=x,mi=x;const euler=[x],milstein=[x];for(const d of v){em=state(em,factor(m,s,dt,d,false));mi=state(mi,factor(m,s,dt,d,true));euler.push(em);milstein.push(mi);}return {euler,milstein};}
export function pairedGbmDyadic(x0,mu,sigma,dt,increments,block){
  x0=int(x0,0,1e6);mu=int(mu,-2048,2048);sigma=int(sigma,0,2048);dt=int(dt,1,1024);
  const d=vec(increments,512,-8192,8192),c=coarse(d,block),T=dt*d.length;
  if(T>65536)throw new RangeError("time horizon exceeds 64");
  const x=x0/S,W=d.reduce((a,b)=>a+b,0);
  const expnt=Number(2n*1024n*(BigInt(mu)*BigInt(T)+BigInt(sigma)*BigInt(W))-BigInt(sigma)**2n*BigInt(T))/(2*S**3);
  let exact=0;
  if(x!==0){exact=Math.abs(expnt)<=700?x*Math.exp(expnt):Math.exp(Math.log(x)+expnt);if(!Number.isFinite(exact)||exact<MIN_NORMAL)throw new RangeError("exact nonzero path leaves normal finite range");}
  const fine=integrate(x,mu,sigma,dt,d),coarseTrace=integrate(x,mu,sigma,dt*block,c);
  return {fine,coarse:coarseTrace,exactFinal:exact,time:T/S,terminalBrownian:W/S,logGrowth:expnt};
}
// Exact reduced ratios for estimates/weight diagnostics; widened centered variance numerator.
function gcd(a,b){a=Math.abs(a);while(b){[a,b]=[b,a%b];}return a;}
function fraction(a,b){const g=gcd(a,b);return [a/g,b/g];}
export function dyadicImportanceEstimate(payoffs,weights){
  const y=vec(payoffs,128,-8192,8192),w=vec(weights,128,0,8192);if(y.length!==w.length)throw new RangeError("sample length mismatch");
  const n=y.length;let Z=0,W=0,W2=0,Q=0n;
  for(let i=0;i<n;i++){const z=y[i]*w[i];Z+=z;W+=w[i];W2+=w[i]*w[i];Q+=BigInt(z)*BigInt(z);}
  const sampleVariance=n===1?null:Number(BigInt(n)*Q-BigInt(Z)**2n)/(n*(n-1)*S**4);
  return {ordinary: fraction(Z,n*S*S),selfNormalized:W===0?null:fraction(Z,S*W),effectiveSize:W===0?null:fraction(W*W,W2),meanWeight:fraction(W,n*S),sampleVariance,standardError:sampleVariance===null?null:Math.sqrt(sampleVariance/n)};
}
