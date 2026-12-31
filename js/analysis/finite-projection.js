// Exact L2[0,1] polynomial projection, finite shifted Legendre basis.
// Integer scaled arithmetic: no floating normal equations or square roots.
export const projectionScale=2520n; // lcm(1,...,9)
const basis=[[1n,0n,0n,0n,0n],[-1n,2n,0n,0n,0n],[1n,-6n,6n,0n,0n],[-1n,12n,-30n,20n,0n],[1n,-20n,90n,-140n,70n]];
function coefficients(v){
  if(!Array.isArray(v)||v.length<1||v.length>5)throw new RangeError('one to five integer coefficients');
  const a=Array.from(v,x=>{
    if(!Number.isSafeInteger(x)||Math.abs(x)>1000)throw new RangeError('coefficient outside [-1000,1000]');
    return BigInt(x);
  });
  while(a.length<5)a.push(0n);
  return a;
}
function dotScaled(a,b){
  let s=0n;
  for(let i=0;i<5;i++)for(let j=0;j<5;j++)s+=a[i]*b[j]*(projectionScale/BigInt(i+j+1));
  return s;
}
export function polynomialInnerProductScaled(a,b){return dotScaled(coefficients(a),coefficients(b));}
export function finiteLegendreProjection(input,count){
  if(!Number.isInteger(count)||count<0||count>5)throw new RangeError('basis count in [0,5]');
  const a=coefficients(input),D=projectionScale;
  const c=basis.slice(0,count).map((b,k)=>BigInt(2*k+1)*dotScaled(a,b));
  const projected=Array(5).fill(0n);
  for(let k=0;k<count;k++)for(let i=0;i<5;i++)projected[i]+=c[k]*basis[k][i];
  const residual=a.map((x,i)=>D*x-projected[i]);
  return {scale:D,basisCoefficientsScaled:c,projectedScaled:projected,residualScaled:residual,
    normSquaredScaled:D*D*dotScaled(a,a),projectionNormSquaredScaled:dotScaled(projected,projected),
    residualNormSquaredScaled:dotScaled(residual,residual),
    residualInnerProductsScaled:basis.slice(0,count).map(b=>dotScaled(residual,b))};
}
