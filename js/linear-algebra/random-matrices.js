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
  if(!Array.isArray(z)||z.length!==count||z.some(x=>!Number.isFinite(x)||Math.abs(x)>1e6)||Object.keys(z).length!==count) throw new RangeError('bad normal variates');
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
function jacobi(A) {
  const n=A.length,scale=Math.max(...A.flat().map(Math.abs));
  if(scale===0)return Array(n).fill(0);
  const a=A.map(r=>r.map(x=>x/scale));
  for(let sweep=0;sweep<=80;sweep++){
    let off=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)off=Math.max(off,Math.abs(a[i][j]));
    if(off<=2e-15)return a.map((r,i)=>r[i]*scale).sort((x,y)=>x-y);
    if(sweep===80)break;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const b=a[i][j];if(Math.abs(b)<=2e-15)continue;
      const d=a[j][j]-a[i][i],t=2*b/(d+(d<0?-1:1)*Math.hypot(d,2*b)),c=1/Math.sqrt(1+t*t),s=t*c;
      a[i][i]-=t*b;a[j][j]+=t*b;a[i][j]=a[j][i]=0;
      for(let k=0;k<n;k++)if(k!==i&&k!==j){const u=a[k][i],v=a[k][j];a[k][i]=a[i][k]=c*u-s*v;a[k][j]=a[j][k]=s*u+c*v;}
    }
  }
  throw new RangeError('Jacobi failed to converge');
}
export function spectralHistogram(values,edges) {
  if(!Array.isArray(values)||values.length>16||values.some(x=>!Number.isFinite(x))||Object.keys(values).length!==values.length||!Array.isArray(edges)||edges.length<2||edges.length>129||Object.keys(edges).length!==edges.length||edges.some((x,i)=>!Number.isFinite(x)||(i>0&&x<=edges[i-1])))throw new RangeError('bad histogram');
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
