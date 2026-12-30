// Exact bounded polynomial pairings and integer sum/difference Haar transforms.
function integer(v,lo,hi){
  if(!Number.isSafeInteger(v)||v<lo||v>hi)throw new RangeError('Integer outside reference domain');
  return v===0?0:v;
}
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);while(b!==0n)[a,b]=[b,a%b];return a;}
function rational(a,b){const g=gcd(a,b);return [a/g,b/g];}
function polynomial(c){
  if(!Array.isArray(c)||c.length<1||c.length>7)throw new RangeError('Expected degree 0..6');
  return Array.from(c,x=>BigInt(integer(x,-1000,1000)));
}
function point(a,d){integer(d,1,1024);return BigInt(integer(a,-4*d,4*d));}
function derive(p,order){
  integer(order,0,6);
  for(let k=0;k<order;k++)p=p.slice(1).map((v,i)=>v*BigInt(i+1));
  return p;
}
function choose(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
const common=d=>420n*d**6n;
function evalNum(p,a,d){
  return p.reduce((s,v,j)=>s+420n*v*a**BigInt(j)*d**BigInt(6-j),0n);
}
export function polynomialDeltaPair(coefficients,a,den,order=0){
  const p=derive(polynomial(coefficients),order),x=point(a,den),d=BigInt(den),sign=order%2?-1n:1n;
  return rational(sign*evalNum(p,x,d),common(d));
}
// Uniform box mollifier radius width/den; derivative in distributional sense.
// Exact bound on polynomial over [center-width,center+width] within [-5,5].
export function polynomialBoxPair(coefficients,a,width,den,order=0){
  const p=derive(polynomial(coefficients),order),x=point(a,den),d=BigInt(den),h=BigInt(integer(width,1,den)),sign=order%2?-1n:1n;
  const D=common(d),delta=sign*evalNum(p,x,d);
  let total=0n;
  for(let j=0;j<p.length;j++)for(let k=0;k<=j;k+=2)
    total+=p[j]*choose(j,k)*x**BigInt(j-k)*h**BigInt(k)*d**BigInt(6-j)*(420n/BigInt(k+1));
  total*=sign;
  let second=0n;
  for(let j=2;j<p.length;j++)second+=abs(p[j])*BigInt(j*(j-1))*5n**BigInt(j-2);
  const boundNum=h*h*second,boundDen=6n*d*d,error=abs(total-delta);
  if(error*boundDen>boundNum*D)throw new Error('Internal mollification bound failure');
  return {pair:rational(total,D),delta:rational(delta,D),error:rational(error,D),bound:rational(boundNum,boundDen)};
}
export function polynomialWeakJump(coefficients,lo,a,hi,den,left,right){
  const p=polynomial(coefficients),L=point(lo,den),x=point(a,den),R=point(hi,den),d=BigInt(den);
  if(!(L<x&&x<R))throw new RangeError('Expected ordered interval and jump');
  const l=BigInt(integer(left,-1000,1000)),r=BigInt(integer(right,-1000,1000)),D=common(d);
  const jump=(r-l)*evalNum(p,x,d),boundary=l*evalNum(p,L,d)-r*evalNum(p,R,d);
  return {negativeIntegral:rational(jump+boundary,D),jump:rational(jump,D),boundary:rational(boundary,D)};
}
function haarLength(a){
  if(!Array.isArray(a)||a.length<1||a.length>1024||(a.length&(a.length-1)))throw new RangeError('Expected power-of-two length 1..1024');
  return a.length;
}
function coefficients(a){
  const n=haarLength(a),p=Array.from(a);
  p[0]=integer(p[0],-n*1000000,n*1000000);
  for(let k=1;k<n;k*=2){const limit=n/k*1000000;for(let j=k;j<2*k;j++)p[j]=integer(p[j],-limit,limit);}
  return p;
}
export function finiteHaarAnalyze(values){
  const n=haarLength(values);let p=Array.from(values,v=>integer(v,-1000000,1000000)),levels=[];
  for(let m=n;m>1;m/=2){
    const sums=[],details=[];
    for(let i=0;i<m;i+=2){sums.push(p[i]+p[i+1]);details.push(p[i]-p[i+1]);}
    levels.push(details);p=sums;
  }
  return [p[0],...levels.reverse().flat()];
}
// Return exact integer n*x even after thresholding; divide by scale for real display.
export function finiteHaarSynthesize(a){
  const c=coefficients(a),n=c.length;let p=[c[0]];
  for(let k=1;k<n;k*=2){
    const next=[];
    for(let i=0;i<k;i++){const d=k*c[k+i];next.push(p[i]+d,p[i]-d);}
    p=next;
  }
  return {scale:n,valuesScaled:p};
}
// Weighted Parseval: n sum x_i² = root² + sum k*d² (detail at support n/k).
export function finiteHaarEnergy(a){
  const c=coefficients(a),n=c.length;let energy=BigInt(c[0])**2n;
  for(let k=1;k<n;k*=2)for(let j=k;j<2*k;j++)energy+=BigInt(k)*BigInt(c[j])**2n;
  return energy;
}
export function finiteHaarThreshold(a,threshold){
  const c=coefficients(a),n=c.length,t=BigInt(integer(threshold,0,32000000));
  let removedEnergy=0n,removed=0;
  for(let k=1;k<n;k*=2)for(let j=k;j<2*k;j++){
    const square=BigInt(c[j])**2n;
    if(square<t*t*BigInt(n/k)){
      if(c[j]!==0){removed++;removedEnergy+=BigInt(k)*square;}
      c[j]=0;
    }
  }
  return {coefficients:c,removed,removedEnergy};
}
