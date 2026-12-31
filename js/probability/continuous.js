// Bounded continuous/discrete probability and standardized repeated-estimator references.
import {nextSeed} from './finite.js';
const SQRT2PI = Math.sqrt(2*Math.PI), LOG_SQRT_PI = Math.log(Math.PI)/2;
const ZMAX=38, P_MIN=1e-300, MOD=4294967296;
function real(x,lo,hi){if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError('outside supported real domain');return x;}
function count(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('outside supported integer domain');return x;}
function probability(p){p=real(p,P_MIN,1);if(p===1)throw new RangeError('probability must be less than 1');return p;}
// Integral from 0 to z of standard-normal density, z in [0,sqrt(3)].
function central(z){let t=z/SQRT2PI,s=t;const x=z*z/2;for(let n=1;n<=128;n++){t*=(-x/n)*(2*n-1)/(2*n+1);s+=t;if(Math.abs(t)<=2e-16*Math.abs(s)||t===0)return s;}throw new RangeError('central series unresolved');}
// Upper regularized incomplete gamma Q(1/2,x) via modified Lentz continued fraction.
function upper(z){const x=z*z/2;if(x<1.5)return 0.5-central(z);
 let b=x+0.5,c=1e300,d=1/b,h=d;
 for(let i=1;i<=256;i++){const a=-i*(i-0.5);b+=2;d=a*d+b;if(Math.abs(d)<1e-300)d=1e-300;c=b+a/c;if(Math.abs(c)<1e-300)c=1e-300;d=1/d;const delta=d*c;h*=delta;if(Math.abs(delta-1)<=2e-15)return 0.5*Math.exp(-x+0.5*Math.log(x)-LOG_SQRT_PI)*h;}
 throw new RangeError('tail continued fraction unresolved');
}
export function normalLaw(z){z=real(z,-ZMAX,ZMAX);const q=upper(Math.abs(z));return {pdf:Math.exp(-z*z/2)/SQRT2PI,cdf:z<0?q:1-q,survival:z<0?1-q:q};}
export function normalQuantile(p,upperTail=false){p=probability(p);if(typeof upperTail!=='boolean')throw new TypeError('upperTail must be boolean');if(p===0.5)return 0;
 const sign=(p<0.5?-1:1)*(upperTail?-1:1),tail=p<0.5?p:1-p;
 const useCentral=tail>0.25,target=useCentral?Math.abs(p-0.5):tail;
 if(useCentral&&target<=1e-9)return sign*target*SQRT2PI;
 let lo=0,hi=useCentral?1:ZMAX;
 for(let i=0;i<64;i++){const mid=lo+(hi-lo)/2;if(mid===lo||mid===hi)break;
  if(useCentral?central(mid)<target:upper(mid)>target)lo=mid;else hi=mid;
 }return sign*(lo+(hi-lo)/2);
}
function rate(lambda){lambda=real(lambda,0,64);if(lambda!==0&&lambda<0.125)throw new RangeError('positive lambda below supported range');return lambda;}
function add(a,x){const t=a[0]+x;a[1]+=Math.abs(a[0])>=Math.abs(x)?(a[0]-t)+x:(x-t)+a[0];a[0]=t;}
function total(a){return a[0]+a[1];}
export function poissonLaw(lambda,k){lambda=rate(lambda);k=count(k,0,256);if(lambda===0)return {pmf:k===0?1:0,cdf:1,survival:0};
 let term=Math.exp(-lambda),lower=[term,0];for(let i=1;i<=k;i++){term*=lambda/i;add(lower,term);}const pmf=term;
 let tail=[0,0];for(let i=k+1;i<=2048;i++){term*=lambda/i;add(tail,term);if(i>lambda&&(term===0||term<=2e-16*total(tail)))break;}
 // The smaller tail is authoritative; complement avoids cancellation for the large value.
 let cdf=total(lower),survival=total(tail);if(cdf<survival)survival=1-cdf;else cdf=1-survival;
 return {pmf,cdf,survival};
}
export function poissonQuantile(lambda,p){lambda=rate(lambda);p=probability(p);if(lambda===0)return 0;let lo=-1,hi=256;while(hi-lo>1){const mid=(lo+hi)>>1,r=poissonLaw(lambda,mid);if(p<=0.5?r.cdf>=p:r.survival<=1-p)hi=mid;else lo=mid;}const target=p<=0.5?p:1-p;for(const k of [hi-1,hi])if(k>=0){const r=poissonLaw(lambda,k),v=p<=0.5?r.cdf:r.survival;if(Math.abs(v-target)<=2e-12*Math.max(v,target))throw new RangeError("quantile boundary unresolved");}return hi;}
export function openUniform(seed){seed=count(seed,0,MOD-1);seed=nextSeed(seed);return {value:(seed+0.5)/MOD,seed};}
export function continuousSamples(kind,seed,n,lambda=0){seed=count(seed,0,MOD-1);n=count(n,0,16384);if(kind!=='normal'&&kind!=='poisson')throw new RangeError('unsupported law');if(kind==='poisson')lambda=rate(lambda);else if(lambda!==0)throw new RangeError('normal is standardized');
 const values=[];for(let i=0;i<n;i++){const u=openUniform(seed);seed=u.seed;values.push(kind==='normal'?normalQuantile(u.value):poissonQuantile(lambda,u.value));}return {values,seed};}
export function meanCoverage(seed,n,repetitions,confidence=0.95){n=count(n,1,256);repetitions=count(repetitions,1,4096);if(n*repetitions>16384)throw new RangeError('draw budget exceeded');seed=count(seed,0,MOD-1);confidence=real(confidence,0.01,0.999999);const critical=normalQuantile((1-confidence)/2,true),se=1/Math.sqrt(n),estimates=[],sum=[0,0],squares=[0,0];let hits=0;
 for(let j=0;j<repetitions;j++){const draw=continuousSamples('normal',seed,n);seed=draw.seed;let a=[0,0];for(const x of draw.values)add(a,x);const m=total(a)/n;estimates.push(m);add(sum,m);add(squares,m*m);if(Math.abs(m)<=critical*se)hits++;}
 const coverage=hits/repetitions,bias=total(sum)/repetitions;return {estimates,seed,hits,coverage,mcSe:Math.sqrt(coverage*(1-coverage)/repetitions),bias,rmse:Math.sqrt(total(squares)/repetitions),standardError:se,critical,halfWidth:critical*se};
}
