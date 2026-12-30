// Physicists' Hermite H_n and scaled ordinary Laguerre Q_n=n! L_n.
// Coefficients are ascending, exactly represented integers for n <= 12.
function validate(family, n) {
  if (!['hermite', 'laguerre'].includes(family) || !Number.isInteger(n) || n < 0 || n > 12)
    throw new RangeError('Expected hermite or laguerre and integer order 0..12');
}
const factors = (family, k) => family === 'hermite' ? [0, 2, 2*k] : [2*k+1, -1, k*k];
function factorial(n) { let f=1; for(let k=2;k<=n;k++) f*=k; return f; }
export function orthogonalCoefficients(family, n) {
  validate(family,n);
  let prev=[], p=[1];
  for(let k=0;k<n;k++) {
    const [a,b,c]=factors(family,k);
    const next=Array.from({length:k+2},(_,j)=>{
      const v=a*(p[j]??0)+b*(p[j-1]??0)-c*(prev[j]??0);
      return v===0?0:v;
    });
    if(!next.every(Number.isSafeInteger)) throw new RangeError('Coefficient not exactly representable');
    [prev,p]=[p,next];
  }
  return p;
}
// O(n) coupled jet recurrence; no expanded-polynomial cancellation from Horner.
export function orthogonalJet(family,n,x) {
  validate(family,n);
  if(typeof x!=='number'||!Number.isFinite(x)|| (family==='hermite'?Math.abs(x)>8:x<0||x>32))
    throw new RangeError('Expected finite x in [-8,8] (Hermite) or [0,32] (Laguerre)');
  let prev=[0,0,0], p=[1,0,0];
  for(let k=0;k<n;k++) {
    const [a,b,c]=factors(family,k), z=a+b*x;
    const next=[z*p[0]-c*prev[0],z*p[1]+b*p[0]-c*prev[1],z*p[2]+2*b*p[1]-c*prev[2]];
    [prev,p]=[p,next];
  }
  const scale=family==='hermite'?1:factorial(n);
  return p.map(v=>v/scale);
}
// Integral of ordinary H_n^2 exp(-x^2) or L_n^2 exp(-x).
export function orthogonalNormSquared(family,n) {
  validate(family,n);
  return family==='hermite'?2**n*factorial(n)*Math.sqrt(Math.PI):1;
}
// Normalized weighted mode; oscillator/radial conventions are explicitly dimensionless.
export function orthogonalMode(family,n,x) {
  return orthogonalJet(family,n,x)[0]*Math.exp(family==='hermite'?-x*x/2:-x/2)/Math.sqrt(orthogonalNormSquared(family,n));
}
