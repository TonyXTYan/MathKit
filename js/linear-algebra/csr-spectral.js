// Canonical bounded integer CSR and finite symmetric spectral/Krylov references.
const CAP=1000000;
function int(x,lo,hi){
  if(!Number.isSafeInteger(x)||x<lo||x>hi)throw new RangeError('Integer outside CSR reference domain');
  return x===0?0:x;
}
function vector(x,n,lo,hi){
  if(!Array.isArray(x)||x.length!==n)throw new RangeError('Invalid vector shape');
  return Array.from(x,v=>int(v,lo,hi));
}
export function canonicalCsr(input){
  if(!input||typeof input!=='object')throw new RangeError('Expected CSR object');
  const rows=int(input.rows,1,256),cols=int(input.cols,1,256);
  if(!Array.isArray(input.values))throw new RangeError('Expected CSR values array');
  const nnz=int(input.values.length,0,4096),values=vector(input.values,nnz,-CAP,CAP);
  const columns=vector(input.columns,nnz,0,cols-1),rowPtr=vector(input.rowPtr,rows+1,0,nnz);
  if(rowPtr[0]!==0||rowPtr[rows]!==nnz)throw new RangeError('Invalid CSR endpoints');
  for(let i=0;i<rows;i++){
    if(rowPtr[i]>rowPtr[i+1])throw new RangeError('CSR pointers must be monotone');
    let previous=-1;
    for(let j=rowPtr[i];j<rowPtr[i+1];j++){
      if(columns[j]<=previous||values[j]===0)throw new RangeError('CSR requires unique sorted columns and nonzero values');
      previous=columns[j];
    }
  }
  return {rows,cols,rowPtr,columns,values};
}
function transpose(m){
  const rowPtr=Array(m.cols+1).fill(0),columns=Array(m.values.length),values=Array(m.values.length);
  for(const c of m.columns)rowPtr[c+1]++;
  for(let i=0;i<m.cols;i++)rowPtr[i+1]+=rowPtr[i];
  const next=rowPtr.slice();
  for(let i=0;i<m.rows;i++)for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++){
    const j=next[m.columns[k]]++;
    columns[j]=i;values[j]=m.values[k];
  }
  return {rows:m.cols,cols:m.rows,rowPtr,columns,values};
}
export function csrTransposeExact(input){return transpose(canonicalCsr(input));}
function exactMatvec(m,x){
  const out=Array(m.rows).fill(0);
  for(let i=0;i<m.rows;i++)for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++)out[i]+=m.values[k]*x[m.columns[k]];
  return out;
}
export function csrMatvecExact(input,x){
  const m=canonicalCsr(input);
  return exactMatvec(m,vector(x,m.cols,-CAP,CAP));
}
function eq(a,b){return a.length===b.length&&a.every((x,i)=>x===b[i]);}
function spectral(input){
  const m=canonicalCsr(input);
  if(m.rows!==m.cols||m.rows>32||m.values.some(x=>Math.abs(x)>1000))throw new RangeError('Spectral domain: square n<=32, |Aij|<=1000');
  const t=transpose(m);
  if(!eq(m.rowPtr,t.rowPtr)||!eq(m.columns,t.columns)||!eq(m.values,t.values))throw new RangeError('Expected exactly symmetric CSR');
  let lower=Infinity,upper=-Infinity;
  for(let i=0;i<m.rows;i++){
    let diag=0,radius=0;
    for(let j=m.rowPtr[i];j<m.rowPtr[i+1];j++)if(m.columns[j]===i)diag=m.values[j];else radius+=Math.abs(m.values[j]);
    lower=Math.min(lower,diag-radius);upper=Math.max(upper,diag+radius);
  }
  return {m,lower,upper};
}
function gcd(a,b){a=a<0n?-a:a;while(b!==0n)[a,b]=[b,a%b];return a;}
function rat(a,b){const g=gcd(a,b);return [a/g,b/g];}
function dotBig(a,b){return a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n);}
export function csrRayleighCertificate(input,x){
  const {m,lower,upper}=spectral(input),v=vector(x,m.cols,-1000,1000);
  const av=exactMatvec(m,v),xx=dotBig(v,v);
  if(xx===0n)throw new RangeError('Zero vector has no Rayleigh quotient');
  const xv=dotBig(v,av),yy=dotBig(av,av),r=yy*xx-xv*xv;
  if(r<0n)throw new Error('Internal Cauchy certificate failure');
  return {rayleigh:rat(xv,xx),residualSquared:rat(r,xx*xx),normSquared:xx,exactEigenpair:r===0n,lower,upper,image:av};
}
// Neumaier sum: bounded matrix entries and iterates, no rigorous FP enclosure.
function sum(a){let s=0,c=0;for(const v of a){const t=s+v;c+=Math.abs(s)>=Math.abs(v)?(s-t)+v:(v-t)+s;s=t;}return s+c;}
function dot(a,b){return sum(a.map((x,i)=>x*b[i]));}
function norm(a){return Math.hypot(...a);}
function floatMatvec(m,x){
  const out=[];
  for(let i=0;i<m.rows;i++){
    const terms=[];
    for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++)terms.push(m.values[k]*x[m.columns[k]]);
    out.push(sum(terms));
  }
  return out;
}
// Exact-product expansion for integer coefficients times stored binary64 values.
// Split only finite bounded iterates; each high/low mantissa times an integer <=1000 is exact.
function trueResidual(m,b,x){
  const out=[];
  for(let i=0;i<m.rows;i++){
    let partials=[];
    const add=v=>{
      let j=0;
      for(let y of partials){
        if(Math.abs(v)<Math.abs(y))[v,y]=[y,v];
        const hi=v+y,lo=y-(hi-v);
        if(lo!==0)partials[j++]=lo;
        v=hi;
      }
      partials.length=j;partials.push(v);
    };
    add(b[i]);
    for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++){
      const a=-m.values[k],v=x[m.columns[k]],product=a*v;
      if(Math.abs(v)>2**500)return NaN;
      const t=134217729*v,hi=t-(t-v),lo=v-hi;
      add(product);add((a*hi-product)+a*lo);
    }
    out.push(sum(partials));
  }
  return norm(out);
}
function inspect(m,v){
  const image=floatMatvec(m,v),vn=norm(v),rayleigh=dot(v,image)/dot(v,v);
  const residual=norm(image.map((u,i)=>u-rayleigh*v[i]))/vn;
  if(!Number.isFinite(rayleigh)||!Number.isFinite(residual))throw new RangeError('Numerical iteration is not finite');
  return {image,rayleigh,residual};
}
export function csrPowerSequence(input,initial,iterations){
  const {m,lower,upper}=spectral(input),v0=vector(initial,m.cols,-1000,1000);
  int(iterations,0,128);
  const vn=norm(v0);
  if(vn===0)throw new RangeError('Zero initial direction');
  let v=v0.map(x=>x/vn);
  const image0=exactMatvec(m,v0),xx=dotBig(v0,v0),xy=dotBig(v0,image0),yy=dotBig(image0,image0);
  const trace=[{rayleigh:Number(xy)/Number(xx),residual:Math.sqrt(Number(yy*xx-xy*xy)/Number(xx*xx))}];
  const w0=norm(image0);
  if(w0===0||iterations===0)return {status:w0===0?'zero-image':'iterations',iterations:0,vector:v,trace,lower,upper};
  v=image0.map(x=>x/w0);
  for(let k=1;k<=iterations;k++){
    const r=inspect(m,v),w=norm(r.image);trace.push({rayleigh:r.rayleigh,residual:r.residual});
    if(w<=64*Number.EPSILON*Math.max(Math.abs(lower),Math.abs(upper)))return {status:'unresolved-image',iterations:k,vector:v,trace,lower,upper};
    if(k===iterations)return {status:'iterations',iterations:k,vector:v,trace,lower,upper};
    v=r.image.map(x=>x/w);
  }
  throw new Error('Internal power iteration failure');
}
// Conservative symmetric positive definite gate: strict positive Gershgorin lower bound.
export function csrConjugateGradient(input,rhs,iterations,tolerance){
  const {m,lower,upper}=spectral(input),b=vector(rhs,m.cols,-CAP,CAP);
  int(iterations,0,128);
  if(lower<=0)throw new RangeError('CG reference requires positive Gershgorin lower bound');
  if(typeof tolerance!=='number'||!Number.isFinite(tolerance)||tolerance<1e-12||tolerance>1)
    throw new RangeError('Expected relative tolerance in [1e-12,1]');
  let x=Array(m.cols).fill(0),r=b.slice(),p=r.slice(),rr=dot(r,r);
  const bnorm=norm(b),trace=[{residual:bnorm,errorBound:bnorm/lower}];
  function done(status){return {status,iterations:trace.length-1,solution:x,trace,lower,upper};}
  if(bnorm===0||tolerance===1)return done('converged');
  for(let k=0;k<iterations;k++){
    const ap=floatMatvec(m,p),den=dot(p,ap);
    if(!(den>0&&rr>0&&Number.isFinite(den)&&Number.isFinite(rr)))return done('breakdown');
    const alpha=rr/den;
    const next=x.map((v,i)=>v+alpha*p[i]),rn=r.map((v,i)=>v-alpha*ap[i]);
    if(!next.every(Number.isFinite)||!rn.every(Number.isFinite))return done('breakdown');
    const trueR=trueResidual(m,b,next);
    if(!Number.isFinite(trueR))return done('breakdown');
    x=next;trace.push({residual:trueR,errorBound:trueR/lower});
    if(trueR<=tolerance*bnorm*(1-16*Number.EPSILON))return done('converged');
    const rrn=dot(rn,rn);
    if(!(rrn>0&&Number.isFinite(rrn)))return done('breakdown');
    const beta=rrn/rr; p=rn.map((v,i)=>v+beta*p[i]);r=rn;rr=rrn;
    if(!p.every(Number.isFinite))return done('breakdown');
  }
  return done('iterations');
}
