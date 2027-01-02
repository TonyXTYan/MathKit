// Bounded single-parameter likelihood models; independent observations.
const Z95=1.959963984540054;
// Nonoverlapping expansion and scaled error-free products under the bounded input domain.
// Scale both operands before splitting so tiny relevant products retain residuals.
const SCALE=2**128, UNSCALE=2**-256;
function grow(e,x){
  let q=x;const out=[];
  for(const v of e){const t=q+v,b=t-q,low=(q-(t-b))+(v-b);if(low!==0)out.push(low);q=t;}
  if(q!==0)out.push(q);return out;
}
export function compensatedSum(xs){
  let e=[];for(const x of xs)e=grow(e,x);
  return e.reduce((s,x)=>s+x,0);
}
export function addScaledProduct(e,x,y){
  const a=x*SCALE,b=y*SCALE,p=a*b;
  if(a===0||b===0)return e;
  const split=x=>{const t=134217729*x,h=t-(t-x);return [h,x-h];};
  const [ah,al]=split(a),[bh,bl]=split(b);
  const low=al*bl-(((p-ah*bh)-al*bh)-ah*bl);
  return grow(grow(e,low),p);
}
export function scaledTotal(e,divisor=1){
  return (compensatedSum(e)/divisor)*UNSCALE;
}
export function accurateDot(xs,ys,bias=0,divisor=1){
  let e=addScaledProduct([],bias,1);
  for(let i=0;i<xs.length;i++)e=addScaledProduct(e,xs[i],ys[i]);
  return scaledTotal(e,divisor);
}
export function boundedNumber(x,lo,hi,label){
  if(!Number.isFinite(x)||x<lo||x>hi)throw new RangeError(label);
  return x;
}
function observations(samples,poisson=false){
  if(!Array.isArray(samples)||samples.length<1||samples.length>4096)throw new RangeError('1..4096 observations');
  return Array.from(samples,x=>{
    boundedNumber(x,poisson?0:-1e6,poisson?4096:1e6,'observation bound');
    if(poisson&&!Number.isInteger(x))throw new RangeError('Poisson observations must be integers');
    return x;
  });
}
function gaussianEval(xs,mu,sigma){
  boundedNumber(mu,-1e6,1e6,'mean bound');boundedNumber(sigma,1e-6,1e6,'known sigma bound');
  const n=xs.length,s=compensatedSum(xs),r=xs.map(x=>x-mu);
  const fisher=n/(sigma*sigma);
  const standardized=r.map(x=>x/sigma);
  return {count:n,estimate:s/n,logLikelihood:-n*(Math.log(sigma)+.5*Math.log(2*Math.PI))-.5*compensatedSum(standardized.map(x=>x*x)),
    score:accurateDot([...xs,mu],[...xs.map(()=>1),-n],0,sigma*sigma),fisherInformation:fisher,standardError:sigma/Math.sqrt(n)};
}
export function gaussianMeanLikelihood(samples,mu,sigma){return gaussianEval(observations(samples),mu,sigma);}
export function gaussianMeanFit(samples,sigma){
  const xs=observations(samples),mu=compensatedSum(xs)/xs.length,r=gaussianEval(xs,mu,sigma);
  const width=Z95*r.standardError;
  return {...r,confidence95:[mu-width,mu+width]};
}
function poissonEval(xs,lambda){
  boundedNumber(lambda,0,1e6,'Poisson mean bound');
  if(lambda!==0&&lambda<1e-6)throw new RangeError('positive Poisson mean at least 1e-6');
  const n=xs.length,total=compensatedSum(xs),estimate=total/n;
  if(lambda===0)return {count:n,total,estimate,logLikelihood:total===0?0:null,score:null,
    fisherInformation:null,standardError:null,status:total===0?'zero-boundary':'impossible-at-zero'};
  const max=Math.max(...xs),fac=[0];for(let k=1;k<=max;k++)fac.push(fac[k-1]+Math.log(k));
  const logLikelihood=compensatedSum(xs.map(k=>k*Math.log(lambda)-lambda-fac[k]));
  return {count:n,total,estimate,logLikelihood,score:accurateDot([lambda],[-n],total,lambda),
    fisherInformation:n/lambda,standardError:Math.sqrt(lambda/n),status:'interior'};
}
export function poissonMeanLikelihood(samples,lambda){return poissonEval(observations(samples,true),lambda);}
export function poissonMeanFit(samples){
  const xs=observations(samples,true);
  return poissonEval(xs,compensatedSum(xs)/xs.length);
}
