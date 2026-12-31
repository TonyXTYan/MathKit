// Bounded integer cylindrical Bessel Y, positive real branch.
import {besselJJet} from './bessel-j.js';
const GAMMA=0.57721566490153286060651209,EPS=Number.EPSILON,MIN=2**-30,MAX=8,COUNT=97;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return x;}
function arg(x){if(typeof x!=='number'||!Number.isFinite(x)||x<MIN||x>MAX)throw new RangeError('positive real argument in [2^-30,8]');return x;}
function gcd(a,b){while(b!==0n){const t=a%b;a=b;b=t;}return a;}
function frac(a,b){const d=gcd(a,b);return [a/d,b/d];}
function plus([a,b],[c,d]){return frac(a*d+b*c,b*d);}
function factorial(n){let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f;}
function harmonic(n){let a=[0n,1n];for(let i=1;i<=n;i++)a=plus(a,[1n,BigInt(i)]);return a;}
export function besselYCoefficients(n,terms){
 n=integer(n,-16,16);terms=integer(terms,1,12);const k=Math.abs(n),orderSign=n<0&&k%2?-1:1;
 const singular=Array.from({length:k},(_,j)=>({power:2*j-k,ratio:frac(factorial(k-j-1),factorial(j)).map(String)}));
 const harmonicWeights=Array.from({length:terms},(_,j)=>plus(harmonic(j),harmonic(k+j)).map(String));
 return {order:n,orderSign,singular,harmonicWeights};
}
function acc(){return {sum:0,c:0,mass:0};}
function add(a,v){const t=a.sum+v;a.c+=Math.abs(a.sum)>=Math.abs(v)?(a.sum-t)+v:(v-t)+a.sum;a.sum=t;a.mass+=Math.abs(v);}
const val=a=>a.sum+a.c;
function hp(n){let h=0;for(let j=1;j<=n;j++)h+=1/j;return h;}
function contribution(a,t,p,x){add(a[0],t);add(a[1],p*t/x);add(a[2],p*(p-1)*t/(x*x));}
export function besselYJet(n,x){
 n=integer(n,-16,16);x=arg(x);const k=Math.abs(n),sign=n<0&&k%2?-1:1,pi=Math.PI;
 const a=[acc(),acc(),acc()];let t=1;
 // Finite singular Laurent contribution: all coefficient magnitudes positive.
 if(k>0){
  for(let j=1;j<=k;j++)t*=2/x;
  for(let j=1;j<k;j++)t*=j;
  for(let j=0;j<k;j++){
   contribution(a,-t/pi,2*j-k,x);
   if(j<k-1)t*=x*x/(4*(j+1)*(k-j-1));
  }
 }
 // Regular correction: psi(j+1)+psi(k+j+1)=H_j+H_(k+j)-2 gamma.
 t=1;for(let j=1;j<=k;j++)t*=x/(2*j);
 let h0=0,h1=hp(k);
 for(let j=0;j<COUNT;j++){
  const p=k+2*j;contribution(a,-(h0+h1-2*GAMMA)*t/pi,p,x);
  t*=-(x*x)/(4*(j+1)*(k+j+1));h0+=1/(j+1);h1+=1/(k+j+1);
 }
 // Logarithmic term and product-rule derivatives; genuine parent J jet reuse.
 const J=besselJJet(k,x),log=Math.log(x/2),c=2/pi;
 add(a[0],c*log*J.value);
 add(a[1],c*J.value/x);add(a[1],c*log*J.derivative);
 add(a[2],2*c*J.derivative/x);add(a[2],-c*J.value/(x*x));add(a[2],c*log*J.secondDerivative);
 const y=a.map(v=>sign*val(v)),ji=J.absoluteRoundoffIndicators;
 const ind=a.map((v,j)=>128*EPS*v.mass+[Math.abs(c*log)*ji[0],c*ji[0]/x+Math.abs(c*log)*ji[1],2*c*ji[1]/x+c*ji[0]/(x*x)+Math.abs(c*log)*ji[2]][j]);
 if(y.some(v=>!Number.isFinite(v))||ind.some(v=>!Number.isFinite(v)))throw new Error('unresolved Bessel Y');
 const jv=sign*J.value,jd=sign*J.derivative,jdd=sign*J.secondDerivative;
 const wronskian=x*(jv*y[1]-jd*y[0]),expected=2/pi;
 const ode=[x*x*y[2],x*y[1],(x*x-k*k)*y[0]],oa=acc();ode.forEach(v=>add(oa,v));
 const scale=oa.mass,odeResidual=scale===0?null:val(oa)/scale;
 return {value:y[0],derivative:y[1],secondDerivative:y[2],singularTerms:k,regularTerms:COUNT,
  absoluteRoundoffIndicators:ind,relativeResolved:y.map((v,j)=>Math.abs(v)>100*ind[j]),
  relativeIndicators:y.map((v,j)=>Math.abs(v)>100*ind[j]?ind[j]/Math.abs(v):null),
  jValue:jv,jDerivative:jd,jSecondDerivative:jdd,scaledWronskian:wronskian,expectedScaledWronskian:expected,
  wronskianResidual:wronskian-expected,normalizedOdeResidual:odeResidual};
}
