// Bounded general finite-support exponential tilt reference, natural logarithms.
const EPS=Number.EPSILON,MIN_THETA=1e-140;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError("bounded integer");return x;}
function real(x,a,b){if(typeof x!=="number"||!Number.isFinite(x)||x<a||x>b)throw new RangeError("bounded finite real");return x;}
function sum(xs){let s=0,c=0;for(const v of xs){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return s+c;}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b];}return a;}
function prepare(values,weights){
 if(!Array.isArray(values)||!Array.isArray(weights)||values.length!==weights.length||values.length<1||values.length>64)throw new RangeError("1..64 weighted support entries");
 const m=new Map();for(let i=0;i<values.length;i++){const x=integer(values[i],-1000,1000),w=integer(weights[i],0,1_000_000);if(w)m.set(x,(m.get(x)||0)+w);}
 if(!m.size)throw new RangeError("positive total weight");
 const xs=Array.from(m.keys()).sort((a,b)=>a-b),ws=xs.map(x=>m.get(x)),total=ws.reduce((a,b)=>a+b,0),num=xs.reduce((a,x,i)=>a+x*ws[i],0);
 const mean=num/total,g=gcd(num,total),range=xs.at(-1)-xs[0],limit=range?Math.min(64,500/range):64;
 return {xs,ws,total,num,mean,range,limit,rational:[num/g,total/g],z:xs.map(x=>(x*total-num)/total)};
}
function expResidual(u){ // exp(u)-1-u
 if(Math.abs(u)>.5)return Math.expm1(u)-u;
 let term=u*u/2,s=term;for(let k=3;k<=28;k++){term*=u/k;s+=term;}return s;
}
function klFactor(u){ // exp(u)*u-exp(u)+1, nonnegative
 if(Math.abs(u)>.5)return Math.exp(u)*u-Math.expm1(u);
 let term=u*u/2,s=term;for(let k=3;k<=28;k++){term*=u/k;s+=(k-1)*term;}return s;
}
function exactMeanEqual(p,x){
 const dy=x*2**26;
 return Number.isInteger(dy)&&BigInt(dy)*BigInt(p.total)===BigInt(p.num)*(2n**26n);
}
function exactMeanOffset(p,x){
 // Error-free product for bounded finite x and total, then center before division.
 const split=134217729,b=p.total,prod=x*b,ca=split*x,cb=split*b;
 const ah=ca-(ca-x),al=x-ah,bh=cb-(cb-b),bl=b-bh;
 const error=((ah*bh-prod)+ah*bl+al*bh)+al*bl;
 return ((prod-p.num)+error)/b;
}
function evaluate(p,theta){
 theta=real(theta,-p.limit,p.limit);
 if(theta!==0&&Math.abs(theta)<MIN_THETA)throw new RangeError("nonzero tilt under-resolution");
 const {xs,ws,total,num,mean,z}=p,anchor=theta>=0?xs.at(-1):xs[0],anchorOffsetBase=(anchor*total-num)/total;
 const d=xs.map(x=>x-anchor),t=z.map(x=>theta*x),m=theta*anchorOffsetBase;
 const normalized=ws.map((w,i)=>w*Math.exp(theta*d[i])),den=sum(normalized),probabilities=normalized.map(x=>x/den);
 const anchorOffset=sum(normalized.map((v,i)=>v*d[i]))/den;
 const variance=sum(normalized.map((v,i)=>v*(d[i]-anchorOffset)**2))/den;
 let centeredCgf,meanShift,logRatios;
 if(m<=32){
  // Centered first moment is exactly zero in integer numerators.
  const delta=sum(ws.map((w,i)=>w*expResidual(t[i])))/total;
  centeredCgf=Math.log1p(delta);
  meanShift=sum(ws.map((w,i)=>w*z[i]*Math.expm1(t[i])))/total/(1+delta);
  logRatios=t.map(x=>x-centeredCgf);
 }else{
  const logNorm=Math.log(den/total);
  centeredCgf=m+logNorm;meanShift=anchorOffsetBase+anchorOffset;
  logRatios=d.map(x=>theta*x-logNorm);
 }
 const cgf=theta*mean+centeredCgf,
  tiltedMean=theta!==0&&Math.abs(anchorOffset)<.25*p.range?anchor+anchorOffset:mean+meanShift,
  rate=sum(ws.map((w,i)=>w*klFactor(logRatios[i])))/total;
 const logProbabilities=ws.map((w,i)=>probabilities[i]>=.5?-Math.log1p(sum(normalized.filter((_,j)=>j!==i))/normalized[i]):Math.log(w/total)+logRatios[i]);
 if(![centeredCgf,cgf,meanShift,tiltedMean,variance,rate,...probabilities,...logProbabilities].every(Number.isFinite)||centeredCgf<0||variance<0||rate<0)throw new RangeError("numerical tilt unresolved");
 // Practical cancellation masks for ordinary mean and uncentered log moment.
 const cgfRelativeResolved=Math.abs(cgf)>1024*EPS*(Math.abs(theta*mean)+centeredCgf);
 const meanRelativeResolved=Math.abs(tiltedMean)>1024*EPS*(Math.abs(mean)+Math.abs(meanShift));
 return {support:xs.slice(),weights:ws.slice(),baseMean:mean,baseMeanRational:p.rational.slice(),theta,thetaLimit:p.limit,centeredCgf,cgf,cgfRelativeResolved,mean:tiltedMean,meanShift,meanRelativeResolved,variance,rate,probabilities,logProbabilities,anchor,anchorOffset};
}
export function finiteCumulant(values,weights,theta){return evaluate(prepare(values,weights),theta);}
export function finiteTiltForMean(values,weights,target){
 const p=prepare(values,weights);target=real(target,-1000,1000);
 const loX=p.xs[0],hiX=p.xs.at(-1),tol=128*EPS*Math.max(1,p.range),shift=exactMeanOffset(p,target);
 const refuse=status=>({status,target,theta:null,rate:null,meanResidual:null,meanTolerance:tol,bracket:null});
 if(target<loX||target>hiX)return refuse("outside-support");
 if(exactMeanEqual(p,target)){const state=evaluate(p,0);return {status:"base-mean",target,theta:0,rate:0,meanResidual:0,meanTolerance:tol,bracket:[0,0],state};}
 if(target===loX||target===hiX){
  const w=target===loX?p.ws[0]:p.ws.at(-1);
  return {status:"endpoint",target,theta:null,direction:target===loX?-1:1,rate:Math.log1p((p.total-w)/w),meanResidual:0,meanTolerance:tol,bracket:null};
 }
 if(Math.abs(shift)<=tol||Math.min(target-loX,hiX-target)<=tol)return refuse("unresolved-target");
 // Inverse uses centered shift away from endpoint and direct anchor gap near endpoint.
 const nearEndpoint=Math.abs(shift)>.25*p.range;
 const diff=s=>nearEndpoint?s.anchorOffset-(target-s.anchor):s.meanShift-shift;
 const positive=shift>0;
 let lo=positive?0:-p.limit,hi=positive?p.limit:0;
 const lower=evaluate(p,lo),upper=evaluate(p,hi),dl=diff(lower),du=diff(upper);
 if(dl>tol||du<-tol)return refuse("tilt-limit");
 if(Math.abs(dl)<=tol||Math.abs(du)<=tol)return refuse("unresolved-target");
 let best=null,error=Infinity,iterations=0;
 for(;iterations<160;iterations++){
  const mid=lo+(hi-lo)/2;if(mid===lo||mid===hi)break;
  const state=evaluate(p,mid),residual=diff(state);
  if(Math.abs(residual)<error){best=state;error=Math.abs(residual);}
  if(residual===0){lo=hi=mid;break;}
  if(residual<0)lo=mid;else hi=mid;
  if(hi-lo<=8*EPS*Math.max(Math.abs(lo),Math.abs(hi)))break;
 }
 if(!best||error>tol)return refuse("unresolved-target");
 return {status:"resolved",target,theta:best.theta,rate:best.rate,meanResidual:error,meanTolerance:tol,bracket:[Math.min(lo,best.theta),Math.max(hi,best.theta)],iterations:iterations+1,state:best};
}
