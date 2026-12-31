// Bounded RBJ-style second-order sections, unit reference gain.
// Cycles/sample, zero initial state. See docs/calibrated-biquad.md.
import { lockIn } from './signals.js';
const PI=Math.PI, MAX=1e100, LENGTH=32768;
const kinds=['lowpass','highpass','bandpass','notch'];
function bound(x,l,h){if(!Number.isFinite(x)||x<l||x>h)throw new RangeError('Bounded real required');return x;}
function count(n,l,h){if(!Number.isInteger(n)||n<l||n>h)throw new RangeError('Bounded integer required');return n;}
function sum(a){let s=0,c=0;for(const v of a){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return s+c;}
function half(f){return [Math.sin(PI*f),Math.sin(PI*(.5-f))];}
function pair(f){const [s,c]=half(Math.abs(f));return [2*c*c-1,Math.sign(f)*2*s*c];}
export function biquad(kind,f0,q){
  if(!kinds.includes(kind))throw new RangeError('Unknown section');
  f0=bound(f0,.005,.495);q=bound(q,.25,16);
  const [s,c]=half(f0),cos0=2*c*c-1,alpha=s*c/q,d=1+alpha,a1=-2*cos0/d,a2=(1-alpha)/d;
  const b=kind==='lowpass'?[s*s/d,2*s*s/d,s*s/d]:kind==='highpass'?[c*c/d,-2*c*c/d,c*c/d]:
    kind==='bandpass'?[alpha/d,0,-alpha/d]:[1/d,a1,1/d];
  const delta=a1*a1-4*a2;
  const rho=delta<0?Math.sqrt(a2):(Math.abs(a1)+Math.sqrt(delta))/2;
  if(!(rho>=0&&rho+1e-12<1))throw new RangeError('Unresolved pole stability');
  const rhoBound=Math.max(rho, (Math.abs(a1)+Math.sqrt(Math.max(0,delta+64*Number.EPSILON)))/2)+1e-12;
  if(!(rhoBound<1))throw new RangeError('Unresolved pole bound');
  return {kind,f0,q,b,a1,a2,rho,rhoBound};
}
function section(spec){if(!Array.isArray(spec)||spec.length!==3)throw new RangeError('Expected [kind,f0,Q]');return biquad(...spec);}
function run(x,c){
  const [b0,b1,b2]=c.b;let x1=0,x2=0,y1=0,y2=0;
  return x.map(v=>{const y=sum([b0*v,b1*x1,b2*x2,-c.a1*y1,-c.a2*y2]);
    if(!Number.isFinite(y)||Math.abs(y)>1e110)throw new RangeError('Filter output outside range');
    x2=x1;x1=v;y2=y1;y1=y;return y;});
}
function samples(x){if(!(Array.isArray(x)||x instanceof Float64Array))throw new RangeError('Expected sample vector');count(x.length,1,LENGTH);return Array.from(x,v=>bound(v,-MAX,MAX));}
function sections(specs){if(!Array.isArray(specs))throw new RangeError('Expected section list');count(specs.length,1,8);return specs.map(section);}
export function filterCascade(x,specs){let v=samples(x);for(const c of sections(specs))v=run(v,c);return v;}
export function biquadResponse(kind,f0,q,f){
  const c=biquad(kind,f0,q);f=bound(f,-.5,.5);
  if(f!==0&&Math.abs(f)<1e-150)throw new RangeError('Underresolved frequency');
  const u=Math.abs(f),[s,t]=half(u),[cos,sin]=pair(f),[s0,t0]=half(c.f0),alpha=s0*t0/c.q;
  // Denominator after multiplication by z, with stable cosine difference.
  const diff=-2*Math.sin(PI*(u+c.f0))*Math.sin(PI*(u-c.f0));
  const dr=2*diff,di=2*alpha*sin,norm=dr*dr+di*di;
  let nr=0,ni=0;
  if(kind==='lowpass')nr=4*s0*s0*t*t;
  else if(kind==='highpass')nr=-4*t0*t0*s*s;
  else if(kind==='bandpass')ni=2*alpha*sin;
  else nr=2*diff;
  const re=(nr*dr+ni*di)/norm,im=(ni*dr-nr*di)/norm,magnitude=Math.hypot(re,im);
  const zero=nr===0&&ni===0;
  // Group delay in samples, derivative w.r.t. radians/sample. Numerator
  // phase is piecewise constant; it is not defined at its exact zeros.
  return {re,im,magnitude,phase:zero?null:Math.atan2(im,re),
    groupDelay:zero?null:(dr*(2*alpha*cos)-di*(-2*sin))/norm};
}
export function cascadeResponse(specs,f){
  let re=1,im=0,groupDelay=0,defined=true;
  for(const c of sections(specs)){
    const r=biquadResponse(c.kind,c.f0,c.q,f),x=re*r.re-im*r.im;
    im=re*r.im+im*r.re;re=x;
    if(r.groupDelay===null)defined=false;else groupDelay+=r.groupDelay;
  }
  const magnitude=Math.hypot(re,im);
  return {re,im,magnitude,phase:defined&&magnitude!==0?Math.atan2(im,re):null,groupDelay:defined&&magnitude!==0?groupDelay:null};
}
export function biquadMetrics(kind,f0,q,n=8192,tolerance=1e-6){
  const c=biquad(kind,f0,q);count(n,3,LENGTH);bound(tolerance,1e-12,1);
  const input=Array(n+1).fill(0);input[0]=1;const h=run(input,c),energy=sum(h.slice(0,n).map(x=>x*x));
  // Bound remaining exact recurrence given these stored tail states.
  const rho=c.rhoBound,k=Math.abs(h[n])+rho*Math.abs(h[n-1]),r=rho*rho;
  const l1Tail=k/(1-rho)**2,l2Tail=k*k*(1+r)/(1-r)**3;
  return {impulse:h.slice(0,n),noiseGain:energy,noiseGainUpper:energy+l2Tail,
    tailL1:l1Tail,tailEnergy:l2Tail,settled:l1Tail<=tolerance,
    enbwUnitCycles:energy/2,enbwUnitCyclesUpper:(energy+l2Tail)/2};
}
export function filteredLockIn(x,f,phase,specs){
  // Existing #102 mixer provides exact-cardinal and near-cardinal phase reduction.
  const coeffs=sections(specs);if(f===0||Math.abs(f)===.5)throw new RangeError('Quadrature calibration excludes DC/Nyquist');
  if(coeffs.some(c=>c.kind!=='lowpass'))throw new RangeError('Lock-in requires unit-DC low-pass sections');
  const r=lockIn(x,f,phase,1);let a=r.mixedX,b=r.mixedY;
  for(const c of coeffs){a=run(a,c);b=run(b,c);}
  return {mixedX:r.mixedX,mixedY:r.mixedY,coherent:r.coherent,
    filtered:a.map((v,i)=>({x:v,y:b[i],amplitude:Math.hypot(v,b[i]),phase:v===0&&b[i]===0?null:Math.atan2(b[i],v)}))};
}
