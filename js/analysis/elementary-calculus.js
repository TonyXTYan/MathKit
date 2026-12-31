// Bounded analytic reference kernels; numerical indicators are not outward-rounded bounds.
const MIN=2**-1022, EPS=Number.EPSILON;
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('bounded real');return x===0?0:x;}
function count(n,lo,hi){if(!Number.isSafeInteger(n)||n<lo||n>hi)throw new RangeError('bounded integer');return n;}
function kind(k){if(!['sin','cos','exp'].includes(k))throw new RangeError('elementary function');return k;}
function sum2(a,b){const s=a+b,z=s-a;return [s,(a-(s-z))+(b-z)];}
function sum(values){let s=0,c=0;for(const v of values){const [t,e]=sum2(s,v);s=t;c+=e;}return s+c;}
function normal(x){if(x!==0&&Math.abs(x)<MIN)throw new RangeError('subnormal result unresolved');return x===0?0:x;}
function logBound(log){if(log===null)return 0;return log<Math.log(MIN)?null:Math.exp(log);}
/** Integral of sin(x), cos(x), or exp(x), with exact orientation and midpoint identity. */
export function elementaryIntegral(f,a,b){
 f=kind(f);a=real(a,-40,40);b=real(b,-40,40);
 if(a===b)return {value:0,relativeResolved:true};
 const sign=a<b?1:-1;if(sign<0)[a,b]=[b,a];
 const [w,we]=sum2(b,-a),[mid2,me]=sum2(a,b),m=mid2/2,e=me/2,h=w/2,he=we/2;
 // Tiny intervals whose width is subnormal cannot give a reliable relative result.
 if(w<MIN)throw new RangeError('interval width unresolved');
 const half=h+he,sinc=half===0?1:(Math.sin(h)*Math.cos(he)+Math.cos(h)*Math.sin(he))/half,sinhc=half===0?1:(Math.sinh(h)*Math.cosh(he)+Math.cosh(h)*Math.sinh(he))/half;
 const sm=Math.sin(m)*Math.cos(e)+Math.cos(m)*Math.sin(e),cm=Math.cos(m)*Math.cos(e)-Math.sin(m)*Math.sin(e);
 const center=f==='sin'?sm:f==='cos'?cm:Math.exp(m)*Math.exp(e),factor=f==='exp'?sinhc:sinc;
 const v=sign*((w*center)*factor+we*center*factor);
 const structuralZero=f==='sin'&&a===-b;
 // Trigonometric cancellation at nonstructural roots: flag rather than certify relative accuracy.
 const relativeResolved=structuralZero||f==='exp'||(Math.abs(center)>64*EPS/1e-6&&Math.abs(factor)>64*EPS/1e-6);
 if(v===0&&!structuralZero&&relativeResolved)throw new RangeError('nonzero integral under-resolved');
 return {value:normal(v),relativeResolved};
}
/** Affine inner/outer radius on a length-parametrized interval; exact physical nonnegativity. */
export function affineWasherVolume(length,outer,inner){
 length=real(length,0,1e90);
 function pair(x){if(!Array.isArray(x)||x.length!==2)throw new RangeError('radius endpoints');return Array.from(x,v=>real(v,0,1e90));}
 const R=pair(outer),r=pair(inner);
 if(R.some((v,i)=>v<r[i]))throw new RangeError('crossed radii');
 if([length,...R,...r].some(x=>x!==0&&x<1e-90))throw new RangeError('scale unresolved');
 const d=R.map((v,i)=>v-r[i]),s=R.map((v,i)=>v+r[i]);
 const quadraticMean=(d[0]*s[0]+(d[0]*s[1]+d[1]*s[0])/2+d[1]*s[1])/3;
 const volume=Math.PI*(length*quadraticMean);
 return {quadraticMean,volume};
}
/** ∫₁ᴿ x^-p dx and exact convergence classification for ∫₁^∞. */
export function powerImproperIntegral(p,R){
 p=real(p,-16,16);R=real(R,1,1e12);
 const d=1-p,l=Math.log(R);
 const partial=d===0?l:Math.expm1(d*l)/d;
 const converges=p>1;
 return {partial,converges,total:converges?1/(p-1):null,tail:converges?Math.exp(d*l)/(p-1):null};
}
/** Degree n Taylor polynomial around zero, analytic Lagrange envelope (rounded evaluation). */
export function elementaryTaylor(f,x,n){
 f=kind(f);x=real(x,-8,8);n=count(n,0,64);
 if(x!==0&&Math.abs(x)<1e-140)throw new RangeError('argument scale unresolved');
 let t=1,logFactorial=0;const terms=[];
 for(let k=0;k<=n;k++){
  if(k>0)t*=x/k;
  terms.push(f==='exp'?t:f==='sin'?(k%2===0?0:(k%4===1?t:-t)):(k%2===1?0:(k%4===0?t:-t)));
  logFactorial+=Math.log(k+1);
 }
 const value=sum(terms),mass=sum(terms.map(Math.abs));
 const logRemainderBound=x===0?null:(n+1)*Math.log(Math.abs(x))-logFactorial+(f==='exp'?Math.max(0,x):0);
 return {value:normal(value),reference:Math[f](x),degree:n,terms,logRemainderBound,remainderBound:logBound(logRemainderBound),roundoffIndicator:64*EPS*mass,relativeResolved:Math.abs(value)>64*EPS*mass/1e-6||mass===0};
}
/** Finite alternating harmonic series; analytic signed remainder and log(2) limit. */
export function alternatingHarmonic(n){
 n=count(n,1,4096);const partial=sum(Array.from({length:n},(_,i)=>(i%2?-1:1)/(i+1)));
 return {partial,limit:Math.LN2,remainderBound:1/(n+1),remainderSign:n%2?-1:1};
}
/** Smooth function flat at zero, but not equal to its Taylor series off zero. */
export function flatTaylorCounterexample(x){
 x=real(x,-2,2);
 if(x===0)return {value:0,logValue:null,taylor:0,positive:false};
 if(Math.abs(x)<1e-140)throw new RangeError('argument scale unresolved');
 const logValue=-((1/x)**2);
 return {value:logBound(logValue),logValue,taylor:0,positive:true};
}
/** n terms 1+r+...+r^(n-1), exact convergence classification for the infinite series. */
export function geometricSeries(r,n){
 r=real(r,-2,2);n=count(n,1,128);
 if(r===0)return {partial:1,converges:true,total:1,tail:0,logAbsTail:null};
 if(r===1)return {partial:n,converges:false,total:null,tail:null,logAbsTail:null};
 const a=n*Math.log(Math.abs(r)),negative=r<0&&n%2===1;
 const numerator=negative?1+Math.exp(a):-Math.expm1(a),partial=numerator/(1-r);
 const converges=Math.abs(r)<1,logAbsTail=converges?a-Math.log1p(-r):null;
 const tail=converges?logBound(logAbsTail):null;
 return {partial:partial===0?0:partial,converges,total:converges?1/(1-r):null,tail:tail===null?null:(negative?-tail:tail),logAbsTail};
}
