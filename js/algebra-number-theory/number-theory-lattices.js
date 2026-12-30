// Bounded integer arithmetic: all intermediate products are safe binary64 integers.
const isInt=(x,cap)=>Number.isSafeInteger(x)&&Math.abs(x)<=cap;
export function continuedFraction(a,b) {
  if(!isInt(a,1e6)||!isInt(b,1e6)||b<=0)throw new RangeError('bad rational');
  a+=0;
  let n=a,d=b,p0=0,p1=1,q0=1,q1=0;
  const rows=[];
  while(d!==0) {
    const k=Math.floor(n/d),r=n-k*d,p=k*p1+p0,q=k*q1+q0;
    rows.push([k,p,q,Math.abs(a*q-b*p),b*q]);
    [n,d,p0,p1,q0,q1]=[d,r,p1,p,q1,q];
  }
  return rows;
}
const det=(a,b)=>a[0]*b[1]-a[1]*b[0];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
const norm=a=>dot(a,a);
const validVec=a=>Array.isArray(a)&&a.length===2&&Array.from(a).every(x=>isInt(x,10000));
export function reduceLattice(a,b) {
  if(!validVec(a)||!validVec(b))throw new RangeError('bad lattice coordinates');
  const determinant=det(a,b);
  if(determinant===0)throw new RangeError('dependent basis');
  a=a.map(x=>x+0);b=b.map(x=>x+0);
  let u=a.slice(),v=b.slice();
  for(let steps=0;steps<=128;steps++) {
    if(norm(v)<norm(u))[u,v]=[v,u];
    const s=norm(u),d=dot(u,v);
    if(2*Math.abs(d)<=s) {
      const coeff=w=>[det(w,b)/determinant+0,det(a,w)/determinant+0];
      const D=det(u,v),sign=Math.sign(D);
      return {basis:[u,v],transform:[coeff(u),coeff(v)],determinant:D,
        reciprocalNumerators:[[sign*v[1]+0,-sign*v[0]+0],[-sign*u[1]+0,sign*u[0]+0]],
        reciprocalDenominator:Math.abs(D),steps};
    }
    if(steps===128)break;
    const k=Math.floor((2*d+s)/(2*s)),w=[v[0]-k*u[0],v[1]-k*u[1]];
    if(norm(w)>=norm(v))throw new RangeError('non-decreasing Gauss step');
    v=w;
  }
  throw new RangeError('Gauss step budget exhausted');
}
