// Real Brownian traces and correctly coupled Ornstein–Uhlenbeck reference.
// Seeded standard normal samples reuse the existing continuous probability stream.
import {continuousSamples} from './continuous.js';
const INPUT_MIN=2**-350,STATE_MIN=2**-450,MOD=2**32;
function real(x,lo,hi,min=0){if(!Number.isFinite(x)||x<lo||x>hi||(x!==0&&Math.abs(x)<min))throw new RangeError('real domain');return x===0?0:x;}
function count(x,lo,hi){if(!Number.isInteger(x)||x<lo||x>hi)throw new RangeError('integer domain');return x;}
function time(dt){return real(dt,0,64,2**-20);}
function rate(k){return real(k,0,64,2**-40);}
function state(x){return real(x,-1e100,1e100,STATE_MIN);}
function vector(a,max){if(!Array.isArray(a)||a.length<1||a.length>max)throw new RangeError('normal vector shape');return Array.from(a,x=>real(x,-8,8,INPUT_MIN));}
function blockSize(b,n){b=count(b,1,n);if(n%b!==0)throw new RangeError('block must divide steps');return b;}
function grow(e,x){let q=x;const out=[];for(const v of e){const t=q+v,b=t-q,low=(q-(t-b))+(v-b);if(low!==0)out.push(low);q=t;}if(q!==0)out.push(q);return out;}
function total(e){return e.reduce((s,x)=>s+x,0);}
function sum(a){let e=[];for(const v of a)e=grow(e,v);return total(e);}
function addProd(e,a,b){if(a===0||b===0)return e;const p=a*b;if(!Number.isFinite(p)||Math.abs(p)<2.2250738585072014e-308)throw new RangeError('product unresolved');const split=x=>{const c=134217729*x,h=c-(c-x);return [h,x-h];};const [ah,al]=split(a),[bh,bl]=split(b);const lo=al*bl-(((p-ah*bh)-al*bh)-ah*bl);return grow(grow(e,lo),p);}
function combine(pairs){let e=[];for(const [a,b] of pairs)e=addProd(e,a,b);return total(e);}
function trace(increments,b){let e=[],q=[],p=[0];for(const d of increments){e=grow(e,d);q=addProd(q,d,d);p.push(total(e));}const c=[],cp=[0];let cq=[];for(let i=0;i<increments.length;i+=b){const d=sum(increments.slice(i,i+b));c.push(d);cq=addProd(cq,d,d);cp.push(p[i+b]);}return {fine:{increments:increments.slice(),path:p,quadraticVariation:total(q)},coarse:{increments:c,path:cp,quadraticVariation:total(cq)}};}
export function brownianTrace(normals,dt,block){const z=vector(normals,4096);dt=time(dt);block=blockSize(block,z.length);if(dt*z.length>64)throw new RangeError('time horizon');const root=Math.sqrt(dt),dw=z.map(v=>state(root*v));return {time:dt*z.length,dt,block,...trace(dw,block)};}
export function seededBrownian(seed,n,dt,block){seed=count(seed,0,MOD-1);n=count(n,1,4096);dt=time(dt);block=blockSize(block,n);if(dt*n>64)throw new RangeError('time horizon');const r=continuousSamples('normal',seed,n);return {...brownianTrace(r.values,dt,block),seed:r.seed,normals:r.values};}
function coeff(k,dt){const h=k*dt;if(h>64)throw new RangeError('k*dt exceeds 64');if(h===0)return {h,decay:1,relaxation:0,c:1,v:1,s:0,integralVariance:dt,covariance:dt,conditionalVariance:0};
 const decay=Math.exp(-h),relaxation=-Math.expm1(-h),c=relaxation/h,v=-Math.expm1(-2*h)/(2*h);let s;
 if(h<=1){let term=1/12,series=term;for(let n=2;n<32;n++){term*=h*h*(2*n)/((2*n-2)*(2*n+2)*(2*n+1));series+=term;if(term<=2e-16*series)break;}s=h*Math.sqrt(decay*series);}
 else{s=Math.sqrt(v-c*c);}
 if(!(s>0)||!Number.isFinite(s))throw new RangeError('conditional OU covariance unresolved');
 return {h,decay,relaxation,c,v,s,integralVariance:dt*v,covariance:dt*c,conditionalVariance:dt*s*s};
}
export function ouCoefficients(k,dt){return coeff(rate(k),time(dt));}
function params(x,k,theta,sigma){return [state(x),rate(k),real(theta,-1e6,1e6,INPUT_MIN),real(sigma,0,1000,INPUT_MIN)];}
function mean(x,theta,a,extra=0){const pairs=a.h<=0.5?[[1,x],[a.relaxation,theta],[-a.relaxation,x]]:[[a.decay,x],[a.relaxation,theta]];pairs.push([1,extra]);return state(combine(pairs));}
function exactStep(x,theta,sigma,a,i){const pairs=a.h<=0.5?[[1,x],[a.relaxation,theta],[-a.relaxation,x]]:[[a.decay,x],[a.relaxation,theta]];pairs.push([sigma,i]);return state(combine(pairs));}
function eulerStep(x,theta,sigma,a,dw){return state(combine([[1,x],[a.h,theta],[-a.h,x],[sigma,dw]]));}
export function ouMoments(x,k,theta,sigma,dt){[x,k,theta,sigma]=params(x,k,theta,sigma);const a=coeff(k,time(dt));return {mean:mean(x,theta,a),variance:sigma*sigma*a.integralVariance,...a};}
function noise(a,dt,z,b){const root=Math.sqrt(dt),dw=state(root*z),i=state(combine([[root*a.c,z],[root*a.s,b]]));return [dw,i];}
export function ouCoupledStep(x,k,theta,sigma,dt,z,bridge){[x,k,theta,sigma]=params(x,k,theta,sigma);dt=time(dt);z=real(z,-8,8,INPUT_MIN);bridge=real(bridge,-8,8,INPUT_MIN);const a=coeff(k,dt),[dw,i]=noise(a,dt,z,bridge);return {dw,integral:i,exact:exactStep(x,theta,sigma,a,i),euler:eulerStep(x,theta,sigma,a,dw),...a};}
function pathInputs(x,k,theta,sigma,dt,n,b){[x,k,theta,sigma]=params(x,k,theta,sigma);dt=time(dt);b=blockSize(b,n);const T=dt*n;if(T>64||k*T>64)throw new RangeError('time or k*time exceeds 64');return [x,k,theta,sigma,dt,b];}
function pathChecked(x,k,theta,sigma,dt,z,bridges,b){const a=coeff(k,dt),aCoarse=coeff(k,dt*b),d=[],is=[],ep=[x],em=[x];for(let j=0;j<z.length;j++){const [dw,i]=noise(a,dt,z[j],bridges[j]);d.push(dw);is.push(i);ep.push(exactStep(ep.at(-1),theta,sigma,a,i));em.push(eulerStep(em.at(-1),theta,sigma,a,dw));}
 const brownian=trace(d,b),ce=[x],cm=[x],ci=[];for(let j=0;j<is.length;j+=b){let integral=0;for(let l=j;l<j+b;l++)integral=state(combine([[a.decay,integral],[1,is[l]]]));ci.push(integral);ce.push(exactStep(ce.at(-1),theta,sigma,aCoarse,integral));cm.push(eulerStep(cm.at(-1),theta,sigma,aCoarse,brownian.coarse.increments[j/b]));}
 return {time:dt*z.length,dt,block:b,brownian,fine:{integrals:is,exact:ep,euler:em},coarse:{integrals:ci,exact:ce,euler:cm},exactFinal:ep.at(-1),coarseExactFinal:ce.at(-1)};
}
export function coupledOuPath(x,k,theta,sigma,dt,normals,bridges,block){const z=vector(normals,1024),bs=vector(bridges,1024);if(bs.length!==z.length)throw new RangeError('normal length mismatch');[x,k,theta,sigma,dt,block]=pathInputs(x,k,theta,sigma,dt,z.length,block);return pathChecked(x,k,theta,sigma,dt,z,bs,block);}
function pairedNormals(seed,n){const r=continuousSamples('normal',seed,2*n),z=[],bs=[];for(let i=0;i<r.values.length;i+=2){z.push(r.values[i]);bs.push(r.values[i+1]);}return {z,bs,seed:r.seed};}
export function seededOuPath(x,k,theta,sigma,dt,seed,n,block){seed=count(seed,0,MOD-1);n=count(n,1,1024);[x,k,theta,sigma,dt,block]=pathInputs(x,k,theta,sigma,dt,n,block);const p=pairedNormals(seed,n);return {...pathChecked(x,k,theta,sigma,dt,p.z,p.bs,block),seed:p.seed,normals:p.z,bridges:p.bs};}
function stats(xs){const n=xs.length,scale=Math.max(...xs.map(Math.abs));if(scale===0)return {mean:0,rmse:0,se:n===1?null:0,sampleVariance:n===1?null:0,rmseSe:null};
 const u=xs.map(v=>v/scale),q=u.map(v=>v*v),qbar=sum(q)/n,rmse=scale*Math.sqrt(qbar),qoff=xs.map(x=>((Math.abs(x)-Math.abs(xs[0]))/scale)*((Math.abs(x)+Math.abs(xs[0]))/scale)),qm=sum(qoff)/n,qv=n===1?null:sum(qoff.map(v=>(v-qm)**2))/(n-1);
 const offsets=xs.map(v=>v-xs[0]),offsetScale=Math.max(...offsets.map(Math.abs));let sv=null,se=null;
 if(n>1){if(offsetScale===0){sv=0;se=0;}else{const v=offsets.map(x=>x/offsetScale),m=sum(v)/n,vnorm=sum(v.map(x=>(x-m)**2))/(n-1);sv=offsetScale*offsetScale*vnorm;se=offsetScale*Math.sqrt(vnorm/n);}}
 const m=offsetScale<=Math.abs(xs[0])/2?xs[0]+sum(offsets)/n:sum(xs)/n;return {mean:m,rmse,se,sampleVariance:sv,rmseSe:qv===null||qbar===0?null:scale*Math.sqrt(qv/n)/(2*Math.sqrt(qbar))};}
export function ouEnsemble(x,k,theta,sigma,dt,seed,n,blocks,repetitions){seed=count(seed,0,MOD-1);n=count(n,1,1024);repetitions=count(repetitions,1,512);if(n*repetitions*2>16384)throw new RangeError('draw budget');if(!Array.isArray(blocks)||blocks.length<1||blocks.length>8)throw new RangeError('blocks shape');blocks=Array.from(blocks,b=>blockSize(b,n));if(new Set(blocks).size!==blocks.length)throw new RangeError('duplicate blocks');[x,k,theta,sigma,dt]=pathInputs(x,k,theta,sigma,dt,n,blocks[0]);const errors=blocks.map(()=>[]),exact=[];
 for(let r=0;r<repetitions;r++){const p=pairedNormals(seed,n);seed=p.seed;for(let j=0;j<blocks.length;j++){const f=pathChecked(x,k,theta,sigma,dt,p.z,p.bs,blocks[j]);if(j===0)exact.push(f.exactFinal);errors[j].push(f.coarse.euler.at(-1)-f.exactFinal);}}
 const s=stats(exact),a=ouMoments(x,k,theta,sigma,dt*n);return {seed,count:repetitions,exactMean:a.mean,exactVariance:a.variance,sampleMean:s.mean,sampleVariance:s.sampleVariance,sampleMeanSe:s.se,levels:blocks.map((b,j)=>{const q=stats(errors[j]);return {block:b,dt:b*dt,strongRmse:q.rmse,meanError:q.mean,weakSe:q.se,rmseSe:q.rmseSe};})};}
export function gbmDriftConversion(drift,sigma,convention){drift=real(drift,-64,64,INPUT_MIN);sigma=real(sigma,0,8,INPUT_MIN);if(convention!=='ito'&&convention!=='stratonovich')throw new RangeError('unknown convention');const correction=sigma*sigma/2;return {itoDrift:convention==='ito'?drift:combine([[1,drift],[sigma,sigma/2]]),stratonovichDrift:convention==='stratonovich'?drift:combine([[1,drift],[-sigma,sigma/2]]),correction};}
