// Bounded finite Gaussian ensembles. Inputs are explicit independent standard-normal variates.
const validInt = (x, lo, hi) => Number.isInteger(x) && x >= lo && x <= hi;
function shape(kind,n,m) {
  if (!validInt(n,1,16) || !validInt(m,1,32) || !['goe','gue','wishart'].includes(kind) || (kind!=='wishart' && m!==n)) throw new RangeError('bad ensemble shape');
  return kind==='goe'?n*(n+1)/2:kind==='gue'?n*n:n*m;
}
export function ensembleNormals(kind,n,m,seed) {
  const count=shape(kind,n,m);
  if(!validInt(seed,0,4294967295)) throw new RangeError('bad seed');
  let s=seed;
  const uniform=()=>{s=(Math.imul(1664525,s)+1013904223)>>>0;return (s+0.5)/4294967296;};
  const a=[];
  while(a.length<count){const r=Math.sqrt(-2*Math.log(uniform())),p=2*Math.PI*uniform();a.push(r*Math.cos(p));if(a.length<count)a.push(r*Math.sin(p));}
  return a;
}
export function ensembleMatrix(kind,n,m,z) {
  const count=shape(kind,n,m);
  if(!Array.isArray(z)||z.length!==count||Array.from(z).some(x=>!Number.isFinite(x)||Math.abs(x)>1e6||(x!==0&&Math.abs(x)<1e-70))) throw new RangeError('bad normal variates');
  const re=Array.from({length:n},()=>Array(n).fill(0)), im=re.map(r=>r.slice());
  let p=0;
  if(kind==='wishart') {
    for(let i=0;i<n;i++)for(let j=i;j<n;j++){let v=0;for(let k=0;k<m;k++)v+=z[i*m+k]*z[j*m+k]/m;re[i][j]=re[j][i]=v;}
  } else {
    for(let i=0;i<n;i++)for(let j=i;j<n;j++) {
      const scale=kind==='goe'?(i===j?Math.sqrt(2/n):1/Math.sqrt(n)):(i===j?1/Math.sqrt(n):1/Math.sqrt(2*n));
      re[i][j]=re[j][i]=z[p++]*scale;
      if(kind==='gue'&&i!==j){im[i][j]=z[p++]*scale;im[j][i]=-im[i][j];}
    }
  }
  return {re,im};
}
function jacobi(A, vectors=false) {
  const n=A.length,scale=Math.max(...A.flat().map(Math.abs));
  const q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  if(scale===0)return vectors?{values:Array(n).fill(0),vectors:q,sweeps:0}:Array(n).fill(0);
  const a=A.map(r=>r.map(x=>x/scale));
  for(let sweep=0;sweep<=80;sweep++){
    let off=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)off=Math.max(off,Math.abs(a[i][j]));
    if(off<=2e-15){const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>a[i][i]-a[j][j]);const values=order.map(i=>a[i][i]*scale);return vectors?{values,vectors:q.map(r=>order.map(i=>r[i])),sweeps:sweep}:values;}
    if(sweep===80)break;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const b=a[i][j];if(Math.abs(b)<=2e-15)continue;
      const d=a[j][j]-a[i][i],t=2*b/(d+(d<0?-1:1)*Math.hypot(d,2*b)),c=1/Math.sqrt(1+t*t),s=t*c;
      if(vectors)for(let k=0;k<n;k++){const u=q[k][i],v=q[k][j];q[k][i]=c*u-s*v;q[k][j]=s*u+c*v;}
      a[i][i]-=t*b;a[j][j]+=t*b;a[i][j]=a[j][i]=0;
      for(let k=0;k<n;k++)if(k!==i&&k!==j){const u=a[k][i],v=a[k][j];a[k][i]=a[i][k]=c*u-s*v;a[k][j]=a[j][k]=s*u+c*v;}
    }
  }
  throw new RangeError('Jacobi failed to converge');
}
export function spectralHistogram(values,edges) {
  if(!Array.isArray(values)||values.length>16||Array.from(values).some(x=>!Number.isFinite(x))||!Array.isArray(edges)||edges.length<2||edges.length>129||Array.from(edges).some((x,i)=>!Number.isFinite(x)||(i>0&&x<=edges[i-1])))throw new RangeError('bad histogram');
  const counts=Array(edges.length-1).fill(0);let below=0,above=0;
  for(const x of values){if(x<edges[0])below++;else if(x>edges.at(-1))above++;else{let i=0;while(i<counts.length-1&&x>=edges[i+1])i++;counts[i]++;}}
  return {counts,below,above};
}
export function ensembleSpectrum(kind,n,m,z,edges) {
  const {re,im}=ensembleMatrix(kind,n,m,z);
  let values;
  if(kind==='gue'){
    const block=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>i<n&&j>=n?-im[i][j-n]:i>=n&&j<n?im[i-n][j]:re[i%n][j%n]));
    const v=jacobi(block),scale=Math.max(...block.flat().map(Math.abs));
    values=Array.from({length:n},(_,i)=>{if(Math.abs(v[2*i]-v[2*i+1])>1e-11*scale)throw new RangeError('GUE pair mismatch');return (v[2*i]+v[2*i+1])/2;});
  }else values=jacobi(re);
  let moment1=0,moment2=0;
  for(let i=0;i<n;i++){moment1+=re[i][i]/n;for(let j=0;j<n;j++)moment2+=(re[i][j]**2+im[i][j]**2)/n;}
  return {values,spacings:values.slice(1).map((x,i)=>x-values[i]),moment1,moment2,...spectralHistogram(values,edges)};
}

// Public spectral depth. The ensemble API and this API share the one cyclic kernel.
const EPS=Number.EPSILON;
function spectralMatrix(a,limit=32) {
  if(!Array.isArray(a)||a.length<1||a.length>limit||Array.from(a).some(r=>!Array.isArray(r)||r.length!==a.length||Array.from(r).some(x=>!Number.isFinite(x)||Math.abs(x)>1e100||(x!==0&&Math.abs(x)<1e-200))))throw new RangeError('bad spectral matrix');
  const scale=Math.max(...a.flat().map(Math.abs))||1;
  if(a.flat().some(x=>x!==0&&Math.abs(x/scale)<1e-100))throw new RangeError('unresolved scale');
  return scale;
}
const dot=(a,b)=>{let sum=0,c=0;for(let i=0;i<a.length;i++){const p=a[i]*b[i],t=sum+p;c+=Math.abs(sum)>=Math.abs(p)?(sum-t)+p:(p-t)+sum;sum=t;}return sum+c;};
const norm=a=>Math.hypot(...a);
export function realEigen2(A) {
  const scale=spectralMatrix(A,2);if(A.length!==2)throw new RangeError('expected 2x2');
  const [a,b,c,d]=A.flat(), [x,y,z,w]=[a,b,c,d].map(v=>v/scale);
  const center=a/2+d/2,h=(a/2-d/2)/scale,m=center/scale, exact=[a,b,c,d].every(v=>Number.isInteger(v)&&Math.abs(v)<=2**24);
  const delta=exact?((a-d)**2+4*b*c)/4/scale/scale:h*h+y*z;
  const unresolved=()=>({kind:'unresolved',values:null,discriminantScaled:delta});
  let roots,kind;
  if(b===0||c===0){roots=[a,d].sort((u,v)=>u-v).map(u=>[u,0]);kind=a!==d?'real':b===0&&c===0?'scalar':'defective';}
  else if(!exact&&Math.abs(delta)<=64*EPS*(h*h+Math.abs(y*z)))return unresolved();
  else if(delta===0){roots=[[center,0],[center,0]];kind='defective';}
  else if(delta<0){roots=[[center,-Math.sqrt(-delta)*scale],[center,Math.sqrt(-delta)*scale]];kind='complex';}
  else {
    const r=Math.sqrt(delta),large=m+(m<0?-r:r);
    const det=exact?(a*d-b*c)/scale/scale:x*w-y*z;
    if(!exact&&Math.abs(det)<=64*EPS*(Math.abs(x*w)+Math.abs(y*z)))return unresolved();
    const small=det/large;
    roots=[large*scale,small*scale].sort((u,v)=>u-v).map(u=>[u,0]);kind='real';
    if(roots[0][0]===roots[1][0])return unresolved();
  }
  if(roots.flat().some(v=>!Number.isFinite(v)))return unresolved();
  return {kind,values:roots,discriminantScaled:delta};
}
export function symmetricEigen(A) {
  const scale=spectralMatrix(A),n=A.length;
  if(A.some((r,i)=>r.some((v,j)=>v!==A[j][i])))throw new RangeError('expected exact stored symmetry');
  const S=A.map(r=>r.map(v=>v/scale)),e=jacobi(S,true),Q=e.vectors,ls=e.values;
  const cols=Array.from({length:n},(_,j)=>Q.map(r=>r[j]));
  const residuals=cols.map((v,j)=>norm(S.map((r,i)=>dot(r,v)-ls[j]*v[i])));
  const orthogonalityResidual=norm(cols.flatMap((u,i)=>cols.map((v,j)=>dot(u,v)-+(i===j))));
  if(norm(residuals)>64*n*EPS||orthogonalityResidual>64*n*EPS)throw new RangeError('unresolved eigenpairs');
  return {values:ls.map(v=>v*scale),vectors:Q,scale,sweeps:e.sweeps,residualsScaled:residuals,orthogonalityResidual};
}
function spectralBoundary(v,scale) {
  if(!Number.isFinite(v)||Math.abs(v)>1e100||(v!==0&&Math.abs(v)<1e-200)||!Number.isFinite(v/scale)||(v!==0&&Math.abs(v/scale)<1e-100))throw new RangeError('bad spectral boundary');return v/scale;
}
export function spectralProjector(A,lo,hi) {
  const e=symmetricEigen(A),n=A.length,l=spectralBoundary(lo,e.scale),h=spectralBoundary(hi,e.scale),ls=e.values.map(v=>v/e.scale),margin=64*n*EPS;
  if(!(l<h)||ls.some(v=>Math.min(Math.abs(v-l),Math.abs(v-h))<=margin))throw new RangeError('unresolved spectral interval');
  const ids=ls.flatMap((v,i)=>v>l&&v<h?[i]:[]),other=ls.flatMap((v,i)=>v>l&&v<h?[]:[i]);
  const gapScaled=ids.length&&other.length?Math.min(...ids.flatMap(i=>other.map(j=>Math.abs(ls[i]-ls[j])))):null;
  const sensitivity=gapScaled===null?0:(norm(e.residualsScaled)+8*n*EPS)/gapScaled;
  if(!Number.isFinite(sensitivity)||sensitivity>1e-6)throw new RangeError('unresolved spectral subspace');
  const P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>ids.length===n?+(i===j):dot(ids.map(k=>e.vectors[i][k]),ids.map(k=>e.vectors[j][k]))));
  return {projector:P,rank:ids.length,indices:ids,marginScaled:margin,gapScaled,sensitivity};
}
export function symmetricResolvent(A,shift) {
  const e=symmetricEigen(A),n=A.length,z=spectralBoundary(shift,e.scale),d=e.values.map(v=>v/e.scale-z),margin=64*n*EPS,distanceScaled=Math.min(...d.map(Math.abs));
  if(distanceScaled<=margin)throw new RangeError('unresolved spectral shift');
  const R=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>dot(e.vectors[i].map((v,k)=>v/d[k]),e.vectors[j])/e.scale));
  if(R.flat().some(v=>!Number.isFinite(v)))throw new RangeError('unresolved resolvent');
  // Residual in the original equation, evaluated with scaled coefficients to avoid overflow.
  const B=A.map((r,i)=>r.map((v,j)=>v/e.scale-(i===j?z:0))),C=R.map(r=>r.map(v=>v*e.scale));
  const residual=norm(B.flatMap((r,i)=>Array.from({length:n},(_,j)=>dot(r,C.map(q=>q[j]))-+(i===j))));
  if(!Number.isFinite(residual)||residual>1e-8)throw new RangeError('unresolved resolvent residual');
  return {matrix:R,distanceScaled,residual};
}
