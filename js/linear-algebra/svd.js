// Small deterministic one-sided Jacobi SVD and related numerical references.
const LIMIT=1e100, MIN_SCALE=1e-100, ORTH=1e-14, MAX_SWEEPS=64;
function finite(x){if(!Number.isFinite(x))throw new RangeError('Non-finite numerical arithmetic');return x;}
function value(x){if(!Number.isFinite(x)||Math.abs(x)>LIMIT)throw new RangeError('Expected finite bounded numbers');return x;}
function vector(x,n){
  if(!(Array.isArray(x)||x instanceof Float64Array)||x.length!==n)throw new RangeError('Expected matching vector');
  return Array.from(x,value);
}
function matrix(a){
  if(!Array.isArray(a)||a.length<1||a.length>128)throw new RangeError('Expected 1–128 rows');
  const n=a[0]?.length;
  if(!Number.isInteger(n)||n<1||n>8||n>a.length)throw new RangeError('Expected tall/square matrix with 1–8 columns');
  return Array.from(a,r=>vector(r,n));
}
function tolerance(t){if(!Number.isFinite(t)||t<1e-12||t>1e-2)throw new RangeError('Rank tolerance must be in [1e-12,1e-2]');return t;}
function count(k,n){if(!Number.isInteger(k)||k<0||k>n)throw new RangeError('Invalid component count');return k;}
// Neumaier for ordinary scalar sums; exact-transform expansions for cancellation-sensitive products.
function sum(values){let s=0,c=0;for(const v of values){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return finite(s+c);}
function grow(e,x){
  let q=x;const out=[];
  for(const v of e){const t=finite(q+v),b=t-q,low=(q-(t-b))+(v-b);if(low!==0)out.push(low);q=t;}
  if(q!==0)out.push(q);return out;
}
function expansion(values){let e=[];for(const v of values)e=grow(e,v);return e;}
function addProduct(e,a,b){
  if(a===0||b===0)return e;
  const p=finite(a*b);
  // Error-free product requires representable low bits; reject unresolved underflow here.
  if(Math.abs(p)<2**-968)throw new RangeError('Under-resolved cancellation-sensitive product');
  // Rescale extreme operands exactly by powers of two before Dekker splitting.
  if(Math.abs(a)>2**995){a*=2**-28;b*=2**28;}
  if(Math.abs(b)>2**995){b*=2**-28;a*=2**28;}
  if(Math.abs(a)<2**-968){a*=2**54;b*=2**-54;}
  if(Math.abs(b)<2**-968){b*=2**54;a*=2**-54;}
  const split=x=>{const t=134217729*x,h=t-(t-x);return [h,x-h];};
  const [ah,al]=split(a),[bh,bl]=split(b),err=al*bl-(((p-ah*bh)-al*bh)-ah*bl);
  return grow(grow(e,finite(err)),p);
}
function preciseDot(a,b){let e=[];for(let i=0;i<a.length;i++)e=addProduct(e,a[i],b[i]);return e;}
function expandedDot(a,b){let e=[];for(let i=0;i<a.length;i++)for(const v of b[i])e=addProduct(e,a[i],v);return sum(e);}
function covarianceEntry(u,v,su,sv,m){
  let e=[];for(const q of preciseDot(u,v))e=addProduct(e,m,q);
  for(const a of su)for(const b of sv)e=addProduct(e,-a,b);
  return sum(e)/(m*(m-1));
}
function anchor(col){
  const lo=Math.min(...col),hi=Math.max(...col);
  return (lo>0&&lo>=hi/2)||(hi<0&&-hi>=-lo/2)?col[0]:0;
}

const dot=(a,b)=>sum(a.map((v,i)=>finite(v*b[i])));
const norm=a=>Math.hypot(...a);
const columns=a=>a[0].map((_,j)=>a.map(r=>r[j]));
const transpose=c=>c[0].map((_,j)=>c.map(v=>v[j]));
const zeros=n=>Array(n).fill(0);
const maxabs=a=>Math.max(...a.flat().map(Math.abs));
function rotate(a,b,c,s){
  for(let i=0;i<a.length;i++){const u=a[i],v=b[i];a[i]=c*u-s*v;b[i]=s*u+c*v;}
}
function orthogonality(cols){
  let e=0;for(let i=0;i<cols.length;i++)for(let j=0;j<=i;j++)
    e=Math.max(e,Math.abs(dot(cols[i],cols[j])-(i===j?1:0)));
  return e;
}
function decompose(a,rt){
  const m=a.length,n=a[0].length,scale=maxabs(a);
  if(scale>0&&scale<MIN_SCALE)throw new RangeError('Nonzero matrix scale below 1e-100');
  const b=columns(a.map(r=>r.map(v=>scale===0?0:v/scale)));
  const v=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?1:0));
  const frob=norm(b.flat()),tiny=ORTH*frob;
  let sweeps=0,converged=false;
  for(;sweeps<MAX_SWEEPS;sweeps++){
    let changed=false;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const alpha=dot(b[i],b[i]),beta=dot(b[j],b[j]),gamma=dot(b[i],b[j]);
      if(Math.sqrt(alpha)<=tiny||Math.sqrt(beta)<=tiny||Math.abs(gamma)<=ORTH*Math.sqrt(alpha)*Math.sqrt(beta))continue;
      const tau=(beta-alpha)/(2*gamma);
      const t=(tau<0?-1:1)/(Math.abs(tau)+Math.hypot(1,tau)),c=1/Math.hypot(1,t),s=c*t;
      rotate(b[i],b[j],c,s);rotate(v[i],v[j],c,s);changed=true;
    }
    if(!changed){converged=true;break;}
  }
  if(!converged)throw new RangeError('Jacobi SVD sweep limit exceeded');
  const ordered=b.map((col,i)=>({i,s:norm(col)})).sort((x,y)=>y.s-x.s||x.i-y.i);
  const singularValues=ordered.map(q=>finite(q.s*scale));
  const rank=ordered.filter(q=>q.s>rt*ordered[0].s).length;
  const right=ordered.map(q=>{
    const col=v[q.i].slice();let k=0;
    for(let j=1;j<n;j++)if(Math.abs(col[j])>Math.abs(col[k]))k=j;
    const sign=col[k]<0?-1:1;return col.map(x=>x*sign);
  });
  const left=ordered.slice(0,rank).map((q,i)=>{
    const sign=dot(v[q.i],right[i])<0?-1:1;
    return b[q.i].map(x=>sign*x/q.s);
  });
  // Compute retained-rank residual in original units to preserve representable tiny errors.
  const errors=[];
  for(let i=0;i<m;i++)for(let j=0;j<n;j++)
    errors.push(a[i][j]-sum(left.map((u,k)=>u[i]*singularValues[k]*right[k][j])));
  const residualNorm=finite(norm(errors)),fullNorm=norm(a.flat()),relativeResidual=fullNorm===0?0:residualNorm/fullNorm;
  return {singularValues,rank,rankThreshold:rt*singularValues[0],conditionEstimate:rank===0?null:singularValues[0]/singularValues[rank-1],left:Array.from({length:m},(_,i)=>left.map(c=>c[i])),
    right:transpose(right),sweeps,residualNorm,relativeResidual,
    orthogonalityError:Math.max(orthogonality(left),orthogonality(right))};
}
/** U contains only retained columns; V contains a complete orthonormal right basis. */
export function smallSvd(a,rankTolerance=1e-12){return decompose(matrix(a),tolerance(rankTolerance));}
function reconstruction(s,m,n,k){
  return Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>
    sum(Array.from({length:k},(_,p)=>s.left[i][p]*s.singularValues[p]*s.right[j][p]))));
}
export function truncatedSvd(a,k,rankTolerance=1e-12){
  const x=matrix(a),m=x.length,n=x[0].length;count(k,n);
  const s=decompose(x,tolerance(rankTolerance)),used=Math.min(k,s.rank),approx=reconstruction(s,m,n,used);
  const residualNorm=norm(x.flatMap((r,i)=>r.map((v,j)=>v-approx[i][j]))),fullNorm=norm(x.flat());
  return {matrix:approx,rank:s.rank,componentsUsed:used,singularValues:s.singularValues,
    residualNorm,relativeResidual:fullNorm===0?0:residualNorm/fullNorm,
    tailEnergy:sum(s.singularValues.slice(used).map(v=>v*v))};
}
export function principalComponents(samples,k,rankTolerance=1e-12){
  const x=matrix(samples),m=x.length,n=x[0].length;count(k,n);
  if(m<2)throw new RangeError('PCA requires at least two samples');
  // Same-sign comparable samples have exact anchor differences (Sterbenz); otherwise use zero.
  const ref=columns(x).map(anchor),offsets=x.map(r=>r.map((v,j)=>v-ref[j])),oc=columns(offsets);
  const totals=oc.map(expansion),meanDelta=totals.map(e=>sum(e)/m),mean=ref.map((r,j)=>sum([r,meanDelta[j]]));
  const centred=offsets.map(r=>r.map((v,j)=>v-meanDelta[j]));
  const scale=maxabs(centred),s=decompose(centred,tolerance(rankTolerance)),used=Math.min(k,s.rank);
  const covariance=oc.map((u,i)=>oc.map((v,j)=>covarianceEntry(u,v,totals[i],totals[j],m)));
  const explainedVariance=s.singularValues.map(v=>finite(v*v/(m-1))),total=sum(explainedVariance);
  const scores=centred.map(r=>Array.from({length:used},(_,j)=>sum(preciseDot(r,s.right.map(c=>c[j])))));
  const projected=scores.map(r=>Array.from({length:n},(_,j)=>sum(preciseDot(r,s.right[j].slice(0,used)))));
  const reconstructed=used===n?x.map(r=>r.slice()):projected.map(r=>r.map((v,j)=>sum(expansion([ref[j],meanDelta[j],v]))));
  const residualNorm=norm(centred.flatMap((r,i)=>r.map((v,j)=>v-projected[i][j])));
  return {mean,covariance,explainedVariance,explainedVarianceRatio:explainedVariance.map(v=>total===0?0:v/total),
    components:s.right,rank:s.rank,componentsUsed:used,scores,reconstructed,residualNorm,
    zeroVariance:scale===0,orthogonalityError:s.orthogonalityError};
}
/** Minimum-norm solution in the retained numerical singular subspace. */
export function leastSquaresFit(a,b,rankTolerance=1e-12){
  const x=matrix(a),m=x.length,n=x[0].length,y=vector(b,m),s=decompose(x,tolerance(rankTolerance));
  const weights=Array.from({length:s.rank},(_,k)=>finite(sum(preciseDot(s.left.map(r=>r[k]),y))/s.singularValues[k]));
  const coefficients=s.right.map(r=>sum(preciseDot(weights,r.slice(0,s.rank))));
  const fits=x.map(r=>preciseDot(r,coefficients)),fitted=fits.map(sum);
  const residualExpansion=fits.map((e,i)=>grow(e.map(v=>-v),y[i])),residual=residualExpansion.map(sum);
  const normalResidual=columns(x).map(c=>expandedDot(c,residualExpansion));
  return {coefficients,fitted,residual,residualNorm:norm(residual),normalResidual,rank:s.rank,singularValues:s.singularValues};
}
/** One step on mean half-square loss. safeMaxRate = m/||A||_F² (null for zero A). */
export function leastSquaresStep(a,b,beta,learningRate){
  const x=matrix(a),m=x.length,n=x[0].length,y=vector(b,m),w=vector(beta,n);
  if(maxabs(x)>0&&maxabs(x)<MIN_SCALE)throw new RangeError('Nonzero matrix scale below 1e-100');
  if(!Number.isFinite(learningRate)||learningRate<0)throw new RangeError('Expected nonnegative finite learning rate');
  const residualExpansion=x.map((r,i)=>grow(preciseDot(r,w),-y[i])),residual=residualExpansion.map(sum);
  const gradient=columns(x).map(c=>expandedDot(c,residualExpansion)/m);
  const next=w.map((v,i)=>sum(addProduct([v],-learningRate,gradient[i])));
  const nextResidual=x.map((r,i)=>sum(grow(preciseDot(r,next),-y[i])));
  const curvature=sum(x.flat().map(v=>v*v))/m;
  const safeMaxRate=curvature===0?null:finite(1/curvature);
  return {gradient,next,loss:dot(residual,residual)/(2*m),nextLoss:dot(nextResidual,nextResidual)/(2*m),
    safeMaxRate,safeStep:safeMaxRate===null||learningRate<=safeMaxRate};
}
