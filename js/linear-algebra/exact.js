// Bounded exact reference arithmetic; rational outputs are canonical strings.
const LIMIT = 1000;
function integer(x) {
  if (!Number.isInteger(x) || Math.abs(x) > LIMIT) throw new RangeError('Expected integer in [-1000,1000]');
  return BigInt(x);
}
function gcd(a,b) {
  a = a < 0n ? -a : a; b = b < 0n ? -b : b;
  while (b) [a,b] = [b,a%b];
  return a;
}
function rat(n,d=1n) {
  if (!d) throw new RangeError('Zero denominator');
  if (d < 0n) { n=-n; d=-d; }
  const g=gcd(n,d); return [n/g,d/g];
}
const zero=()=>rat(0n), one=()=>rat(1n);
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>rat(a*c,b*d);
const div=([a,b],[c,d])=>rat(a*d,b*c);
const nonzero=q=>q[0]!==0n;
const string=([a,b])=>b===1n?String(a):a+'/'+b;
function matrix(A) {
  if (!Array.isArray(A) || A.length<1 || A.length>6) throw new RangeError('Expected 1–6 rows');
  const n=A[0]?.length;
  if (!Number.isInteger(n)||n<1||n>6) throw new RangeError('Expected 1–6 columns');
  return Array.from(A,r=>{
    if (!Array.isArray(r)||r.length!==n) throw new RangeError('Expected rectangular matrix');
    return Array.from(r,x=>rat(integer(x)));
  });
}
function vector(b,m) {
  if (!Array.isArray(b)||b.length!==m) throw new RangeError('Expected matching right-hand side');
  return Array.from(b,x=>rat(integer(x)));
}
/** Exact Gauss–Jordan elimination. First nonzero pivot, zero-based indices.
 * Returns R=E[A|b], rank, pivot/free indices, particular solution and kernel basis,
 * or a left-null witness y with y^T A=0 and y^T b≠0. Does not mutate input. */
export function exactLinearSystem(A,b) {
  const a=matrix(A), m=a.length,n=a[0].length, rhs=vector(b,m);
  const rows=a.map((r,i)=>[...r,rhs[i],...Array.from({length:m},(_,j)=>i===j?one():zero())]);
  const pivots=[], operations=[]; let k=0;
  for(let j=0;j<n && k<m;j++) {
    const p=rows.findIndex((r,i)=>i>=k&&nonzero(r[j]));
    if(p<0) continue;
    if(p!==k) operations.push(["swap",String(k),String(p)]);
    [rows[k],rows[p]]=[rows[p],rows[k]];
    const pivot=rows[k][j];
    if (pivot[0]!==pivot[1]) operations.push(["scale",String(k),string(div(one(),pivot))]);
    rows[k]=rows[k].map(v=>div(v,pivot));
    for(let i=0;i<m;i++) if(i!==k&&nonzero(rows[i][j])) {
      const factor=rows[i][j];
      operations.push(["subtract",String(i),String(k),string(factor)]);
      rows[i]=rows[i].map((v,l)=>add(v,neg(mul(factor,rows[k][l]))));
    }
    pivots.push(j); k++;
  }
  const free=Array.from({length:n},(_,j)=>j).filter(j=>!pivots.includes(j));
  const bad=rows.findIndex(r=>!r.slice(0,n).some(nonzero)&&nonzero(r[n]));
  const kernel=free.map(f=>{
    const v=Array.from({length:n},(_,j)=>j===f?one():zero());
    pivots.forEach((j,i)=>{v[j]=neg(rows[i][f]);}); return v.map(string);
  });
  const particular=Array.from({length:n},zero);
  pivots.forEach((j,i)=>{particular[j]=rows[i][n];});
  return {rank:k,pivots,free,operations,reduced:rows.map(r=>r.slice(0,n+1).map(string)),
    left:rows.map(r=>r.slice(n+1).map(string)),kernel,
    particular:bad<0?particular.map(string):null,witness:bad<0?null:rows[bad].slice(n+1).map(string)};
}
/** Exact 2D map and signed area of its image of the unit square. */
export function exactMap2(A,v) {
  const a=matrix(A);
  if(a.length!==2||a[0].length!==2) throw new RangeError('Expected 2 × 2 matrix');
  const x=vector(v,2);
  return {image:a.map(r=>string(add(mul(r[0],x[0]),mul(r[1],x[1])))),
    determinant:string(add(mul(a[0][0],a[1][1]),neg(mul(a[0][1],a[1][0]))))};
}
