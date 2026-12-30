// Exact bounded rational reference. Intermediate BigInt operations, reduced pairs
// must fit the common safe-integer contract. No floating-point covariance repair.
const LIMIT=9007199254740991n;
function integer(x,l,u){if(!Number.isSafeInteger(x)||x<l||x>u)throw new RangeError("invalid bounded integer");return x===0?0:x;}
function vector(v,n,l,u){if(!Array.isArray(v)||v.length!==n)throw new RangeError("invalid vector shape");return Array.from(v,x=>integer(x,l,u));}
function rows(a,max,d,l,u){if(!Array.isArray(a)||a.length<1||a.length>max)throw new RangeError("invalid matrix shape");return Array.from(a,v=>vector(v,d,l,u));}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw new RangeError("zero denominator");if(d<0n){n=-n;d=-d;}let a=n<0n?-n:n,b=d;while(b){[a,b]=[b,a%b];}n/=a;d/=a;if(n< -LIMIT||n>LIMIT||d>LIMIT)throw new RangeError("reduced rational exceeds safe range");return [n,d];}
const A=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),B=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),M=(x,y)=>F(x[0]*y[0],x[1]*y[1]),D=(x,y)=>F(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],zero=()=>F(0);
const output=x=>Array.isArray(x)?x.map(output):typeof x==="bigint"?Number(x):x;
function dot(x,y){let v=zero();for(let i=0;i<x.length;i++)v=A(v,M(x[i],y[i]));return v;}
function sumInt(v){return v.reduce((a,b)=>a+BigInt(b),0n);}
function choose(n,k){k=Math.min(k,n-k);let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function betaMass(a,b,n,k){return F(choose(a+k-1,k)*choose(b+n-k-1,n-k),choose(a+b+n-1,n));}
export function finiteBayesExact(prior,likelihood){
  if(!Array.isArray(prior)||prior.length<1||prior.length>128)throw new RangeError("invalid support size");
  const n=prior.length,p=vector(prior,n,0,10000),l=vector(likelihood,n,0,10000),P=sumInt(p);
  if(P===0n)throw new RangeError("zero prior mass");
  const u=p.map((v,i)=>BigInt(v)*BigInt(l[i])),Z=sumInt(u);
  return {evidence:output(F(Z,P*10000n)),prior:output(p.map(v=>F(v,P))),posterior:Z===0n?null:output(u.map(v=>F(v,Z)))};
}
export function betaBinomialExact(a,b,n,k,future){
  a=integer(a,1,16);b=integer(b,1,16);n=integer(n,0,16);k=integer(k,0,n);future=integer(future,0,16);
  const ap=a+k,bp=b+n-k,t=ap+bp;
  return {posterior:[ap,bp],countEvidence:output(betaMass(a,b,n,k)),mean:output(F(ap,t)),variance:output(F(ap*bp,t*t*(t+1))),predictive:output(Array.from({length:future+1},(_,j)=>betaMass(ap,bp,future,j)))};
}
function factor(H){
  const n=H.length,L=Array.from({length:n},()=>Array.from({length:n},zero)),diag=[];
  for(let j=0;j<n;j++){
    let d=H[j][j];for(let k=0;k<j;k++)d=B(d,M(M(L[j][k],L[j][k]),diag[k]));
    if(d[0]<=0n)throw new RangeError("matrix is not positive definite");
    diag.push(d);L[j][j]=F(1);
    for(let i=j+1;i<n;i++){let v=H[i][j];for(let k=0;k<j;k++)v=B(v,M(M(L[i][k],L[j][k]),diag[k]));L[i][j]=D(v,d);}
  }
  // Exact reconstruction certificate.
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    let z=zero();for(let k=0;k<n;k++)z=A(z,M(M(L[i][k],diag[k]),L[j][k]));
    if(!eq(z,H[i][j]))throw new Error("LDL reconstruction failure");
  }
  return {L,diag};
}
function solve(H,L,diag,b){
  const n=b.length,y=[],z=[],x=Array.from({length:n},zero);
  for(let i=0;i<n;i++){let v=b[i];for(let k=0;k<i;k++)v=B(v,M(L[i][k],y[k]));y.push(v);z.push(D(v,diag[i]));}
  for(let i=n-1;i>=0;i--){let v=z[i];for(let k=i+1;k<n;k++)v=B(v,M(L[k][i],x[k]));x[i]=v;}
  const residual=H.map((r,i)=>B(dot(r,x),b[i]));if(residual.some(v=>v[0]!==0n))throw new Error("nonzero exact residual");
  return {x,residual};
}
export function exactSpdConditioningSolve(matrix,rhs){
  if(!Array.isArray(matrix)||matrix.length<1||matrix.length>6)throw new RangeError("invalid SPD size");
  const n=matrix.length,H=rows(matrix,6,n,-4096,4096),b=vector(rhs,n,-4096,4096);
  for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(H[i][j]!==H[j][i])throw new RangeError("matrix must be symmetric");
  const K=H.map(r=>r.map(v=>F(v))),{L,diag}=factor(K),sol=solve(K,L,diag,b.map(v=>F(v)));
  return {L:output(L),diagonal:output(diag),solution:output(sol.x),residual:output(sol.residual)};
}
function features(a,max,d){return rows(a,max,d,-8,8);}
function gram(X,Y){return X.map(x=>Y.map(y=>x.reduce((s,v,i)=>s+v*y[i],0)));}
export function exactFeatureGaussian(train,test,observations,noise){
  if(!Array.isArray(train)||train.length<1||!Array.isArray(train[0])||train[0].length<1||train[0].length>4)throw new RangeError("invalid feature dimension");
  const p=train[0].length,X=features(train,6,p),U=features(test,6,p),y=vector(observations,X.length,-64,64);noise=integer(noise,1,64);
  const K=gram(X,X),C=gram(U,X),T=gram(U,U),system=K.map((r,i)=>r.map((v,j)=>v+(i===j?noise:0))),H=system.map(r=>r.map(v=>F(v))),{L,diag}=factor(H);
  const alpha=solve(H,L,diag,y.map(v=>F(v))),cross=C.map(r=>r.map(v=>F(v))),sol=cross.map(r=>solve(H,L,diag,r));
  const mean=cross.map(r=>dot(r,alpha.x)),cov=T.map((r,i)=>r.map((v,j)=>B(F(v),dot(cross[i],sol[j].x))));
  for(let i=0;i<U.length;i++){if(cov[i][i][0]<0n)throw new Error("negative exact posterior variance");for(let j=0;j<i;j++)if(!eq(cov[i][j],cov[j][i]))throw new Error("asymmetric exact posterior covariance");}
  const beta=Array.from({length:p},(_,j)=>dot(X.map(r=>F(r[j])),alpha.x));
  const check=U.map(r=>dot(r.map(v=>F(v)),beta));if(check.some((v,i)=>!eq(v,mean[i])))throw new Error("feature inverse identity failure");
  return {kernelTrain:K,kernelCross:C,kernelTest:T,system,L:output(L),diagonal:output(diag),alpha:output(alpha.x),linearWeights:output(beta),posteriorMean:output(mean),posteriorCovariance:output(cov),observationVariance:output(cov.map((r,i)=>A(r[i],F(noise)))),residual:output(alpha.residual),crossResiduals:output(sol.map(r=>r.residual))};
}
