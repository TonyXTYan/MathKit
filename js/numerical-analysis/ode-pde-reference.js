// Bounded analytic and finite-difference reference kernels. No replacement for existing solvers.
function bounded(x,lo,hi) {
  if(typeof x!=='number'||!Number.isFinite(x)||x<lo||x>hi) throw new RangeError('Value outside reference domain');
  return x;
}
function state(a,n=a?.length) {
  if(!(Array.isArray(a)||a instanceof Float64Array)||a.length!==n||n<3||n>16384)
    throw new RangeError('Invalid grid');
  return Array.from(a,v=>bounded(v,-1e100,1e100));
}
// Neumaier sum of bounded terms; all intermediate values remain far below overflow.
function sumTerms(...a){
  let sum=0,correction=0;
  for(const x of a){
    const next=sum+x;
    correction+=Math.abs(sum)>=Math.abs(x)?(sum-next)+x:(x-next)+sum;
    sum=next;
  }
  return sum+correction;
}
function scaledTerms(weights,values){
  const max=Math.max(...values.map(Math.abs));
  const k=max>0&&max<2**-970?2**52:1;
  return sumTerms(...values.map((v,i)=>(v*k)*weights[i]))/k;
}
// Bounded stored-input product expansions. Scale each factor before splitting;
// all terms share 2^192. Pad each shorter product with an exact power of two.
function grow(e,x){
  let q=x;const out=[];
  for(const v of e){const t=q+v,b=t-q,lo=(q-(t-b))+(v-b);if(lo!==0)out.push(lo);q=t;}
  if(q!==0)out.push(q);return out;
}
function productParts(a,b){
  const p=a*b,split=x=>{const t=134217729*x,h=t-(t-x);return [h,x-h];};
  const [ah,al]=split(a),[bh,bl]=split(b);
  return [al*bl-(((p-ah*bh)-al*bh)-ah*bl),p];
}
function expandedTerms(terms){
  let e=[];
  for(const factors of terms){
    if(factors.some(x=>x===0))continue;
    const a=factors.map(x=>x*2**32).sort((x,y)=>Math.abs(y)-Math.abs(x));
    let part=[a[0]];
    for(let i=1;i<a.length;i++){
      let next=[];
      for(const x of part){const [lo,hi]=productParts(x,a[i]);next=grow(grow(next,lo),hi);}
      part=next;
    }
    const pad=2**(32*(6-a.length));
    for(const x of part)e=grow(e,x*pad);
  }
  return sumTerms(...e)*2**-192;
}
function preciseWeighted(weights,values,terms){
  const r=scaledTerms(weights,values),m=Math.max(...values.map(Math.abs));
  return m>=2**-970&&Math.abs(r)>=.125*m?r:expandedTerms(terms);
}
function nearDamping(x,v,omega,gamma,t,q){
  const z2=(q*t)**2*(omega>=gamma?-1:1);
  let cd=0,sd=0,a=1,b=1;
  for(let k=1;k<=8;k++){a*=z2/((2*k-1)*(2*k));b*=z2/((2*k)*(2*k+1));cd+=a;sd+=b;}
  // Keep baseline cancellation separate from the small cos/sinc corrections.
  const position=expandedTerms([[x],[v,t],[gamma,x,t],[cd,x],[sd,v,t],[sd,gamma,x,t]]);
  const velocity=expandedTerms([[v],[-1,gamma,v,t],[-1,omega,omega,x,t],[cd,v],[-1,sd,gamma,v,t],[-1,sd,omega,omega,x,t]]);
  const e=Math.exp(-gamma*t);return [e*position,e*velocity];
}
function overdamped(x,v,omega,gamma,t,q){
  if(x===0&&v===0)return [0,0];
  const slow=-omega*omega/(gamma+q),fast=-gamma-q;
  // Scale both initial data exactly by a power of two before evaluating the
  // characteristic residual. The larger modal factor remains well conditioned.
  const exponent=Math.max(-1022,Math.floor(Math.log2(Math.max(Math.abs(x),Math.abs(v)))));
  const scale=2**(-exponent),X=x*scale,V=v*scale;
  let a=expandedTerms([[V],[-1,fast,X]]),b=expandedTerms([[V],[-1,slow,X]]);
  const residual=expandedTerms([[V,V],[2,gamma,X,V],[omega,omega,X,X]]);
  if(Math.abs(a)<Math.abs(b)&&b!==0) a=residual/b;
  else if(a!==0) b=residual/a;
  // Restore amplitude first; split exponentials to avoid losing a representable
  // large-amplitude decay when exp(fast*t) alone underflows.
  const decay=(amplitude,z)=>{const e=Math.exp(z/2);return (amplitude*e)*e;};
  const A=(a/(2*q))/scale,B=(-b/(2*q))/scale;
  return [expandedTerms([[decay(A,slow*t)],[decay(B,fast*t)]]),
          expandedTerms([[decay(slow*A,slow*t)],[decay(fast*B,fast*t)]])];
}
function dim(n,min,max) {
  if(!Number.isInteger(n)||n<min||n>max) throw new RangeError('Invalid grid dimension');
  return n;
}
// dx/dt = r x(1-x), for normalized populations in [0,1].
export function logisticReference(x,r,t) {
  bounded(x,0,1);bounded(r,-16,16);bounded(t,0,32);
  if(x===0||x===1||r===0||t===0) return x;
  const z=Math.log(x)-Math.log1p(-x)+r*t;
  if(z>=0) return 1/(1+Math.exp(-z));
  const e=Math.exp(z);return e/(1+e);
}
function sinc(z) { return Math.abs(z)<1e-4 ? 1-z*z/6+z**4/120 : Math.sin(z)/z; }
// x'' + 2 gamma x' + omega^2 x = 0. Near critical damping uses scaled sinc/exprel.
export function dampedOscillatorReference(x,v,omega,gamma,t) {
  bounded(x,-1e50,1e50);bounded(v,-1e50,1e50);bounded(omega,2**-20,16);bounded(gamma,0,16);bounded(t,0,32);
  if(t===0) return [x,v];
  const q=Math.sqrt(Math.abs(omega-gamma)*(omega+gamma));
  const z0=q*t;
  if(z0<.05)return nearDamping(x,v,omega,gamma,t,q);
  if(omega<gamma)return overdamped(x,v,omega,gamma,t,q);
  const z=q*t,e=Math.exp(-gamma*t),C=e*Math.cos(z),S=e*t*sinc(z);
  return [expandedTerms([[x,C],[x,gamma,S],[v,S]]),
          expandedTerms([[v,C],[-1,v,gamma,S],[-1,omega,omega,x,S]])];
}
// Signed Courant number a*dt/dx. Stable periodic donor-cell step.
export function upwindTransport(values,c) {
  const p=state(values),n=dim(p.length,3,4096);bounded(c,-1,1);
  const a=Math.abs(c);
  return p.map((u,i)=>{
    const donor=p[(i+(c>=0?n-1:1))%n];
    return u===donor||a===0?u:a===1?donor:preciseWeighted([1-a,a],[u,donor],[[u],[-1,a,u],[a,donor]]);
  });
}
function waveState(values,boundary,n) {
  const p=state(values,n);
  dim(p.length,3,4096);
  if(boundary!=='periodic'&&boundary!=='fixed') throw new RangeError('Unknown wave boundary');
  if(boundary==='fixed'&&(p[0]!==0||p.at(-1)!==0))throw new RangeError('Fixed endpoints must be zero');
  return p;
}
function waveWeight(c){
  bounded(c,0,1);const s=c*c;
  if(c>0&&s<2**-1021)throw new RangeError('Under-resolved squared Courant number');
  return [s,(1-c)*(1+c)];
}
// vdt is dt times initial velocity, not velocity in physical units.
export function waveStart(values,vdt,c,boundary='fixed') {
  const p=waveState(values,boundary),v=waveState(vdt,boundary,p.length),[s,m]=waveWeight(c),n=p.length;
  return p.map((u,i)=>boundary==='fixed'&&(i===0||i===n-1)?0:preciseWeighted([m,1,.5*s,.5*s],[u,v[i],p[(i+n-1)%n],p[(i+1)%n]],[[u],[v[i]],[-1,c,c,u],[.5,c,c,p[(i+n-1)%n]],[.5,c,c,p[(i+1)%n]]]));
}
// Leapfrog solution u^{j+1}=2u^j-u^{j-1}+c² delta2(u^j).
export function waveStep(previous,current,c,boundary='fixed') {
  const p=waveState(current,boundary),old=waveState(previous,boundary,p.length),[s,m]=waveWeight(c),n=p.length;
  return p.map((u,i)=>boundary==='fixed'&&(i===0||i===n-1)?0:preciseWeighted([2*m,-1,s,s],[u,old[i],p[(i+n-1)%n],p[(i+1)%n]],[[2,u],[-1,old[i]],[-2,c,c,u],[c,c,p[(i+n-1)%n]],[c,c,p[(i+1)%n]]]));
}
// One Jacobi iteration, equal spacing, row-major rectangular fixed boundary.
export function laplaceJacobi(values,rows,cols) {
  dim(rows,3,128);dim(cols,3,128);
  const p=state(values,rows*cols),out=p.slice();
  let residual=0;
  for(let i=1;i<rows-1;i++)for(let j=1;j<cols-1;j++){
    const k=i*cols+j;
    const v=sumTerms(p[k-1],p[k+1],p[k-cols],p[k+cols])/4;
    out[k]=v;residual=Math.max(residual,Math.abs(v-p[k]));
  }
  return {values:out,residual};
}
