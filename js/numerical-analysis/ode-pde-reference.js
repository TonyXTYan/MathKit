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
function exprel(z) { return Math.abs(z)<1e-4 ? 1+z/2+z*z/6+z**3/24+z**4/120 : Math.expm1(z)/z; }
// x'' + 2 gamma x' + omega^2 x = 0. Near critical damping uses scaled sinc/exprel.
export function dampedOscillatorReference(x,v,omega,gamma,t) {
  bounded(x,-1e50,1e50);bounded(v,-1e50,1e50);bounded(omega,2**-20,16);bounded(gamma,0,16);bounded(t,0,32);
  if(t===0) return [x,v];
  const q=Math.sqrt(Math.abs(omega-gamma)*(omega+gamma));
  const z0=q*t;
  if(z0<1e-4){
    const z2=z0*z0, sign=omega>=gamma?-1:1, cd=sign*z2/2+z2*z2/24, sd=sign*z2/6+z2*z2/120;
    const e=Math.exp(-gamma*t), S=e*t*(1+sd), D=e*((1-gamma*t)+cd-gamma*t*sd);
    return [x*(e*(1+cd)+gamma*S)+v*S,v*D-omega*omega*x*S];
  }
  let C,S;
  if(omega>=gamma) {
    const z=q*t,e=Math.exp(-gamma*t);
    C=e*Math.cos(z);S=e*t*sinc(z);
  } else {
    const slow=-omega*omega/(gamma+q), fast=-gamma-q, e=Math.exp(slow*t),z=-2*q*t;
    if(q*t>=0.05){
      const A=(v-fast*x)/(2*q), B=(slow*x-v)/(2*q);
      const u=A*e,w=B*Math.exp(fast*t);
      return [u+w,slow*u+fast*w];
    }
    C=0.5*e*(1+Math.exp(z)); S=e*t*exprel(z);
  }
  return [x*(C+gamma*S)+v*S,v*(C-gamma*S)-omega*omega*x*S];
}
// Signed Courant number a*dt/dx. Stable periodic donor-cell step.
export function upwindTransport(values,c) {
  const p=state(values),n=dim(p.length,3,4096);bounded(c,-1,1);
  const a=Math.abs(c);
  return p.map((u,i)=>{
    const donor=p[(i+(c>=0?n-1:1))%n];
    return u===donor||a===0?u:a===1?donor:scaledTerms([1-a,a],[u,donor]);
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
  return p.map((u,i)=>boundary==='fixed'&&(i===0||i===n-1)?0:scaledTerms([m,1,0.5*s,0.5*s],[u,v[i],p[(i+n-1)%n],p[(i+1)%n]]));
}
// Leapfrog solution u^{j+1}=2u^j-u^{j-1}+c² delta2(u^j).
export function waveStep(previous,current,c,boundary='fixed') {
  const p=waveState(current,boundary),old=waveState(previous,boundary,p.length),[s,m]=waveWeight(c),n=p.length;
  return p.map((u,i)=>boundary==='fixed'&&(i===0||i===n-1)?0:scaledTerms([2*m,-1,s,s],[u,old[i],p[(i+n-1)%n],p[(i+1)%n]]));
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
