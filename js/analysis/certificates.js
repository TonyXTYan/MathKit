// Exact, bounded analytical reference certificates; no sampling or float proof.
function int(x, lo, hi, label) {
  if (!Number.isSafeInteger(x) || x < lo || x > hi) throw new RangeError(label);
  return x;
}
const QMAX=1000000, NMAX=1000000000000;
function tolerance(p,q){return [BigInt(int(p,1,QMAX,'epsilon numerator')),BigInt(int(q,1,QMAX,'epsilon denominator'))];}
function index(n){return BigInt(int(n,0,NMAX,'sequence index'));}
function kindCheck(kind){if(kind!=='reciprocal'&&kind!=='half-geometric')throw new RangeError('unknown sequence');}
function accepted(kind,p,q,n){
  // 2^20 > maximum denominator; no enormous exponentiation.
  return kind==='reciprocal' ? p*(n+1n)>q : n>=20n || p*(2n**n)>q;
}
export function sequenceWitness(kind,p,q){
  kindCheck(kind);const [P,Q]=tolerance(p,q);
  if(kind==='reciprocal')return Number(Q/P);
  let n=0n;while(!accepted(kind,P,Q,n))n++;
  return Number(n);
}
export function checkSequenceWitness(kind,p,q,n){
  kindCheck(kind);const [P,Q]=tolerance(p,q);return accepted(kind,P,Q,index(n));
}
function quadraticBound(a,b,c,p,q){
  const A=BigInt(int(a,-1000,1000,'quadratic coefficient'));
  const B=BigInt(int(b,-1000,1000,'linear coefficient'));
  const C=BigInt(int(c,-1000,1000,'centre'));
  const [P,Q]=tolerance(p,q);
  const L=abs(A)*(2n*abs(C)+1n)+abs(B);
  return [L,P,Q];
}
export function quadraticDelta(a,b,c,p,q){
  const [L,P,Q]=quadraticBound(a,b,c,p,q);const den=Q*(L+1n);
  return P>=den?[1n,1n]:[P,den];
}
function ratioInteger(x){
  if(typeof x!=='bigint'){x=BigInt(int(x,1,1e13,'candidate delta component'));}
  if(x<1n||x>10000000000000n)throw new RangeError('candidate delta component');
  return x;
}
// Sufficient analytical certificate, not an optimality/counterexample test.
export function checkQuadraticDelta(a,b,c,p,q,num,den){
  const [L,P,Q]=quadraticBound(a,b,c,p,q);const N=ratioInteger(num),D=ratioInteger(den);
  return N<=D&&Q*L*N<=P*D;
}
const abs=x=>x<0n?-x:x;
// For f_n(x)=x^n, on [0,1], n>=0, 0^0=1, limit 0 for x<1 and 1 at x=1.
export function pointwisePowerWitness(a,b,p,q){
  const B=BigInt(int(b,1,QMAX,'point denominator'));
  const A=BigInt(int(a,0,Number(B),'point numerator'));
  const [P,Q]=tolerance(p,q);
  if(A===B)return {limit:1,n:0};
  const num=B*Q,den=(B-A)*P;
  return {limit:0,n:Number((num+den-1n)/den)};
}
export function nonuniformPowerWitness(n){
  const N=BigInt(int(n,1,QMAX,'power index'));
  // Bernoulli: (1-1/(2n))^n >= 1/2, point x<1.
  return {point:[2n*N-1n,2n*N],errorLowerBound:[1n,2n]};
}

export function checkPointwisePowerWitness(a,b,p,q,n){
  const B=BigInt(int(b,1,QMAX,'point denominator'));
  const A=BigInt(int(a,0,Number(B),'point numerator'));
  const [P,Q]=tolerance(p,q),N=index(n);
  return A===B||Q*B<P*(B+N*(B-A));
}
