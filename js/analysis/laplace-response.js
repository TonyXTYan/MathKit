// Bounded analytic unilateral Laplace transforms and causal response.
// Complex numbers are [real,imaginary]; no arbitrary function eval.
function bounded(x,lo,hi,label){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError(label);return x;}
const rate=a=>bounded(a,-50,50,'rate in [-50,50]');
const vRate=a=>bounded(a,-20,20,'Volterra rate/coupling in [-20,20]');
const time=t=>bounded(t,-10,10,'time in [-10,10]');
const positiveTime=t=>bounded(t,0,10,'response time in [0,10]');
const scalar=(z,k)=>[z[0]*k,z[1]*k];
const mul=(x,y)=>[x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]];
function reciprocal(x,y){
  const r=Math.hypot(x,y);
  if(r<1e-12)throw new RangeError('pole separation below 1e-12');
  const d=r*r;return [x/d,-y/d];
}
function shift(a,sigma,omega){
  rate(a);bounded(sigma,-1000,1000,'real s bound');bounded(omega,-1000,1000,'imaginary s bound');
  if(!(sigma>a))throw new RangeError('outside unilateral ROC: Re(s)>a required');
  return sigma-a;
}
/** t^k exp(a t), unilateral (t>=0), k=0..8. */
export function laplaceExponentialPolynomial(a,k,sigma,omega){
  const d=shift(a,sigma,omega);
  if(!Number.isInteger(k)||k<0||k>8)throw new RangeError('integer polynomial degree in [0,8]');
  const z=reciprocal(d,omega);let w=z;
  for(let j=1;j<=k;j++)w=scalar(mul(w,z),j);
  return w;
}
/** exp(a t) cos(freq t) or sin(freq t), real frequency. */
export function laplaceOscillation(kind,a,freq,sigma,omega){
  const d=shift(a,sigma,omega);rate(freq);
  if(kind!=='cos'&&kind!=='sin')throw new RangeError('unknown oscillator');
  if(freq===0)return kind==='sin'?[0,0]:reciprocal(d,omega);
  const left=reciprocal(d,omega-freq),right=reciprocal(d,omega+freq);
  const product=mul(left,right);
  return kind==='cos'?mul([d,omega],product):scalar(product,freq);
}
/** causal Green kernel G_a(t-tau), H(0)=1 right limit. */
export function causalGreen(a,t,tau=0){
  rate(a);time(t);time(tau);
  const dt=t-tau;
  if(dt>10)throw new RangeError('causal lag exceeds 10');
  return dt<0?0:Math.exp(a*dt);
}
function exprelNegative(z){
  // Absolute Taylor remainder < 1.4e-23 for |z|<=1e-4.
  if(Math.abs(z)<=1e-4)return 1+z*(1/2+z*(1/6+z*(1/24+z/120)));
  return Math.expm1(z)/z;
}
/** (exp(a t) H * exp(b t) H)(t); symmetric, repeated pole safe. */
export function exponentialConvolution(a,b,t){
  rate(a);rate(b);time(t);
  if(t<=0)return 0;
  return (t*exprelNegative(-Math.abs(a-b)*t))*Math.exp(Math.max(a,b)*t);
}
/** y'=a y + exp(b t), initial y(0)=y0; t>=0. */
export function firstOrderResponse(a,b,y0,t){
  rate(a);rate(b);bounded(y0,-1e6,1e6,'initial value bound');positiveTime(t);
  return y0*Math.exp(a*t)+exponentialConvolution(a,b,t);
}
/** y(t)=exp(b t)+lambda (exp(a t) * y)(t). */
export function volterraExponentialResponse(a,b,lambda,t){
  vRate(a);vRate(b);vRate(lambda);positiveTime(t);
  const c=a+lambda,C=exponentialConvolution(c,b,t);
  // Algebraically equivalent branches avoid cancellation of a dominant exponential
  // when its coefficient vanishes (e.g. b=a and negative lambda).
  return b>c?Math.exp(c*t)+(b-a)*C:Math.exp(b*t)+lambda*C;
}
/** Explicit left-rectangle Volterra rule on a uniform causal grid, O(steps). */
export function volterraExponentialGrid(a,b,lambda,T,steps){
  vRate(a);vRate(b);vRate(lambda);bounded(T,1e-10,10,'grid duration in [1e-10,10]');
  if(!Number.isInteger(steps)||steps<1||steps>4096)throw new RangeError('grid steps in [1,4096]');
  const h=T/steps,r=Math.exp(a*h),q=r*(1+lambda*h);
  const times=[],values=[],auxiliary=[];let z=0;
  for(let i=0;i<=steps;i++){
    const t=i*h,f=Math.exp(b*t),y=f+lambda*z;
    times.push(t);values.push(y);auxiliary.push(z);
    if(i<steps)z=q*z+(r*h)*f;
  }
  return {times,values,auxiliary,step:h,homogeneousMultiplier:q,contractive:Math.abs(q)<1};
}
/** Exact pole structure of the supported family; real input domain still guarded. */
export function laplaceTransformInfo(kind,a,parameter){
  rate(a);
  if(kind==='poly'){
    if(!Number.isInteger(parameter)||parameter<0||parameter>8)throw new RangeError('integer polynomial degree in [0,8]');
    return {roc:'strict-right',boundary:a,poles:[{point:[a,0],order:parameter+1}],evaluatorRequiresRealGreaterThan:a};
  }
  if(kind!=='cos'&&kind!=='sin')throw new RangeError('unknown transform family');
  rate(parameter);
  if(parameter===0&&kind==='sin')return {roc:'all-complex',boundary:null,poles:[],evaluatorRequiresRealGreaterThan:a};
  const v=Math.abs(parameter);
  const poles=v===0?[{point:[a,0],order:1}]:[{point:[a,-v],order:1},{point:[a,v],order:1}];
  return {roc:'strict-right',boundary:a,poles,evaluatorRequiresRealGreaterThan:a};
}
