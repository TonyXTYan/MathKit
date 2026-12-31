// Real periodic Fourier–Galerkin Burgers. Explicit reuse of normalized radix2 FFT.
import {radix2Fft} from '../analysis/radix2-fft.js';
function real(x,a,b){if(!Number.isFinite(x)||x<a||x>b)throw new RangeError('numeric domain');return x;}
function parameter(x,a,b){x=real(x,a,b);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError('nonzero parameter under resolution');return x;}
function amplitude(x){x=real(x,-16,16);if(x!==0&&Math.abs(x)<1e-100)throw new RangeError('initial mode amplitude under resolution');return x;}
function integer(x,a,b){if(!Number.isInteger(x))throw new RangeError('integer domain');return real(x,a,b);}
function two(a,b){const s=a+b,v=s-a;return [s,(a-(s-v))+(b-v)];}
function prod(a,b){const p=a*b;if(a===0||b===0)return [0,0];const split=x=>{const t=134217729*x,h=t-(t-x);return [h,x-h];};const[ah,al]=split(a),[bh,bl]=split(b);return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)];}
function sum(a){let e=[];for(const x of a){let q=x,out=[];for(const v of e){const[s,l]=two(q,v);if(l!==0)out.push(l);q=s;}if(q!==0)out.push(q);e=out;}return e.reduce((s,x)=>s+x,0);}
function checked(mean,modes,n,nu){
 mean=parameter(mean,-64,64);nu=parameter(nu,0,1);if(!Array.isArray(modes))throw new RangeError('modal shape');const K=integer(modes.length,1,128);
 n=integer(n,8,1024);if((n&(n-1))!==0||n<=3*K)throw new RangeError('dealias grid requires power of two N>3K');
 const c=Array.from(modes,p=>{if(!Array.isArray(p)||p.length!==2)throw new RangeError('modal pair');return [amplitude(p[0]),amplitude(p[1])];});
 return {mean,c,n,nu,K};
}
function maxabs(a){return a.reduce((m,v)=>Math.max(m,Math.abs(v)),0);}
function coeff(c,k){return k===0||Math.abs(k)>c.length?[0,0]:k>0?c[k-1]:[c[-k-1][0],-c[-k-1][1]];}
function inverse(c,n){const s=maxabs(c.flat());if(s===0)return {fluctuation:Array(n).fill(0),normalized:Array(n).fill(0),scale:0,imaginaryResidual:0};
 const b=Array.from({length:n},()=>[0,0]);for(let k=1;k<=c.length;k++){let[x,y]=c[k-1];b[k]=[x/s,y/s];b[n-k]=[x/s,-y/s];}
 const t=radix2Fft(b,true);return {fluctuation:t.map(p=>p[0]*s),normalized:t.map(p=>p[0]),scale:s,imaginaryResidual:maxabs(t.map(p=>p[1]))*s};
}
function direct(c,k){const re=[],im=[];for(let p=-c.length;p<=c.length;p++){
 const q=k-p;if(p===0||q===0||Math.abs(q)>c.length)continue;const [a,b]=coeff(c,p),[x,y]=coeff(c,q);
 re.push(...prod(a,x),...prod(-b,y));im.push(...prod(a,y),...prod(b,x));
 }return [sum(re),sum(im)];
}
function flux(c,g,n){
 if(g.scale===0)return {convolution:c.map(()=>[0,0]),directComponents:0};
 const F=radix2Fft(g.normalized.map(x=>[x*x,0])),convolution=[],threshold=1e-8*2*c.length;let directComponents=0;
 for(let k=1;k<=c.length;k++){
  const [x,y]=F[k],r=F[n-k],a=.5*sum([x,r[0]]),b=.5*sum([y,-r[1]]),needA=Math.abs(a)<=threshold,needB=Math.abs(b)<=threshold,exact=needA||needB?direct(c,k):[0,0];
  directComponents+=Number(needA)+Number(needB);
  convolution.push([needA?exact[0]:(a*g.scale)*g.scale,needB?exact[1]:(b*g.scale)*g.scale]);
 }
 return {convolution,directComponents};
}
function energy(c,nu){
 const scale=maxabs(c.flat());if(scale===0)return {fluctuationEnergy:0,dissipation:0,tailFraction:0,energyUnderflow:false};
 const q=c.map(p=>p.map(x=>x/scale)),squares=q.map(([x,y])=>sum([...prod(x,x),...prod(y,y)])),en=sum(squares),dn=sum(squares.flatMap((v,i)=>prod((i+1)**2,v)));
 const fluctuationEnergy=(en*scale)*scale,dissipation=((2*nu*dn)*scale)*scale,tail=c.slice(Math.floor(2*c.length/3)),ts=maxabs(tail.flat());
 const ratio=ts/scale,tn=ts===0?0:sum(tail.flatMap(p=>p.flatMap(v=>prod(v/ts,v/ts)))),tailFraction=(tn/en*ratio)*ratio;
 return {fluctuationEnergy,dissipation,tailFraction,energyUnderflow:fluctuationEnergy===0||(nu>0&&dissipation===0)||(ts>0&&tailFraction===0)};
}
function energyDerivative(c,d){
 const scale=maxabs(c.flat()),ds=maxabs(d.flat());if(scale===0||ds===0)return 0;
 if(scale<1e-150||ds<1e-150){const n=sum(c.flatMap(([x,y],i)=>[...prod(x/scale,d[i][0]/ds),...prod(y/scale,d[i][1]/ds)]));return ((2*n)*scale)*ds;}
 return sum(c.flatMap(([x,y],i)=>[...prod(2*x,d[i][0]),...prod(2*y,d[i][1])]));
}
function state(mean,c,n,nu){
 const g=inverse(c,n),f=flux(c,g,n),peak=maxabs(g.fluctuation),derivative=c.map(([x,y],i)=>{
 const k=i+1,[a,b]=f.convolution[i];return [sum([...prod(mean,k).flatMap(v=>prod(v,y)),...prod(.5*k,b),...prod(nu,-k*k).flatMap(v=>prod(v,x))]),sum([...prod(mean,-k).flatMap(v=>prod(v,x)),...prod(-.5*k,a),...prod(nu,-k*k).flatMap(v=>prod(v,y))])];
 });
 const E=energy(c,nu),actual=energyDerivative(c,derivative);
 return {fftCalls:g.scale===0?0:2,derivative,convolution:f.convolution,directComponents:f.directComponents,fluctuation:g.fluctuation,imaginaryResidual:g.imaginaryResidual,peakFluctuation:peak,...E,energyDerivative:actual,energyBalanceResidual:sum([actual,E.dissipation])};
}
export function spectralBurgersRhs(mean,modes,n,nu=0){const z=checked(mean,modes,n,nu);return state(z.mean,z.c,z.n,z.nu);}
function stepAllowed(c,z,dt,s){return c.every(p=>p.every(x=>Number.isFinite(x)&&Math.abs(x)<=16))&&s.peakFluctuation<=128&&sum([-.25,...prod(dt,z.K).flatMap(v=>[...prod(v,Math.abs(z.mean)),...prod(v,s.peakFluctuation)])])<=0&&sum([-.5,...prod(dt,z.nu).flatMap(v=>prod(v,z.K*z.K))])<=0;}
function add(c,d,h){return c.map((p,i)=>p.map((v,j)=>sum([v,...prod(h,d[i][j])])));}
function finalStep(c,a,b,d,e,dt){return c.map((p,i)=>p.map((v,j)=>sum([v,...[a,b,d,e].flatMap((q,k)=>prod(dt*(k===1||k===2?1/3:1/6),q[i][j]))])));}
function samples(mean,fluctuation){const values=fluctuation.map(v=>sum([mean,v])),scale=maxabs(fluctuation),visibility=scale===0?0:maxabs(values.map((v,i)=>sum([v,-mean,-fluctuation[i]])))/scale;return {values,sampleVisibility:visibility};}
export function spectralBurgersSolve(mean,modes,n,nu,dt,steps,recordEvery=1){
 const z=checked(mean,modes,n,nu);dt=real(dt,1e-12,.1);steps=integer(steps,0,512);recordEvery=integer(recordEvery,1,512);
 let c=z.c,s=state(mean,c,n,nu),accepted=0,reason=null,frames=[],transforms=s.fftCalls,directComponents=s.directComponents;
 const frame=(k,q,r)=>({step:k,time:k*dt,modes:q,fluctuationEnergy:r.fluctuationEnergy,dissipation:r.dissipation,tailFraction:r.tailFraction,energyUnderflow:r.energyUnderflow,energyBalanceResidual:r.energyBalanceResidual,peakFluctuation:r.peakFluctuation});
 frames.push(frame(0,c,s));
 for(let i=0;i<steps;i++){
  if(!stepAllowed(c,z,dt,s)){reason='practical step/scale limit';break;}
  const a=s.derivative,bc=add(c,a,dt/2),b=state(mean,bc,n,nu);transforms+=b.fftCalls;directComponents+=b.directComponents;
  if(!stepAllowed(bc,z,dt,b)){reason='practical stage limit';break;}
  const dc=add(c,b.derivative,dt/2),d=state(mean,dc,n,nu);transforms+=d.fftCalls;directComponents+=d.directComponents;
  if(!stepAllowed(dc,z,dt,d)){reason='practical stage limit';break;}
  const ec=add(c,d.derivative,dt),e=state(mean,ec,n,nu);transforms+=e.fftCalls;directComponents+=e.directComponents;
  if(!stepAllowed(ec,z,dt,e)){reason='practical stage limit';break;}
  const next=finalStep(c,a,b.derivative,d.derivative,e.derivative,dt),q=state(mean,next,n,nu);transforms+=q.fftCalls;directComponents+=q.directComponents;
  if(!stepAllowed(next,z,dt,q)){reason='practical final stage limit';break;}
  c=next;s=q;accepted=i+1;if(accepted%recordEvery===0||accepted===steps)frames.push(frame(accepted,c,s));
 }
 if(frames.at(-1).step!==accepted)frames.push(frame(accepted,c,s));
 return {resolved:accepted===steps,reason,acceptedSteps:accepted,time:accepted*dt,mean,modes:c,frames,...s,...samples(mean,s.fluctuation),fftCalls:transforms,directComponentsTotal:directComponents};
}
