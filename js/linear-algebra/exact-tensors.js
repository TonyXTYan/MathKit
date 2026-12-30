// Bounded real integer reference. All intermediate integers are exactly representable.
function matrix(a) {
  if (!Array.isArray(a) || a.length < 1 || a.length > 8 ||
      !Array.isArray(a[0]) || a[0].length < 1 || a[0].length > 8)
    throw new RangeError('Expected 1..8 rectangular matrix dimensions');
  const n = a[0].length;
  for (const r of a) {
    if (!Array.isArray(r) || r.length !== n) throw new RangeError('Ragged matrix');
    for (let j = 0; j < n; j++)
      if (!Number.isInteger(r[j]) || Math.abs(r[j]) > 16) throw new RangeError('Expected integer entries in [-16,16]');
  }
  return a;
}
const build = (m,n,f) => Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const sum = (n,f) => {let s=0; for(let k=0;k<n;k++) s+=f(k); return s;};
const tr = a => build(a[0].length,a.length,(i,j)=>a[j][i]);
const mul = (a,b) => build(a.length,b[0].length,(i,j)=>sum(b.length,k=>a[i][k]*b[k][j]));
const trace = a => sum(a.length,i=>a[i][i]);

export function exactTensorContract(a,b) {
  matrix(a); matrix(b);
  if (a[0].length!==b.length) throw new RangeError('Contracted dimensions differ');
  return mul(a,b);
}
export function exactTensorKronecker(a,b) {
  matrix(a); matrix(b);
  let m=b.length,n=b[0].length;
  return build(a.length*m,a[0].length*n,(i,j)=>a[Math.floor(i/m)][Math.floor(j/n)]*b[i%m][j%n]);
}
export function exactOperatorCommutator(a,b) {
  matrix(a);matrix(b);
  const n=a.length;
  if (a[0].length!==n || b.length!==n || b[0].length!==n) throw new RangeError('Expected matching square operators');
  const ab=mul(a,b),ba=mul(b,a);
  return {matrix:build(n,n,(i,j)=>ab[i][j]-ba[i][j]),traceA:trace(a),traceB:trace(b)};
}
export function exactBipartiteReduction(a) {
  matrix(a);
  const left=mul(a,tr(a)),right=mul(tr(a),a),denominator=trace(left);
  if (!denominator) throw new RangeError('Zero state cannot be normalized');
  return {left,right,denominator,purityNumerator:sum(left.length,i=>sum(left.length,j=>left[i][j]**2)),purityDenominator:denominator**2};
}
// K are scaled by 1/sqrt(scale). Apply to left factor, retaining Gram witness.
export function exactRealKrausChannel(a,ks,scale) {
  matrix(a);
  if (!Array.isArray(ks) || ks.length<1 || ks.length>8 || !Number.isInteger(scale) || scale<1 || scale>16384)
    throw new RangeError('Expected 1..8 Kraus matrices and positive integer scale <=16384');
  const n=a.length;
  for (const k of ks) {matrix(k);if(k.length!==ks[0].length || k[0].length!==n) throw new RangeError('Kraus shapes differ');}
  const products=ks.map(k=>mul(tr(k),k));
  const completeness=build(n,n,(i,j)=>sum(ks.length,k=>products[k][i][j]));
  if (!completeness.every((r,i)=>r.every((v,j)=>v===(i===j?scale:0)))) throw new RangeError('Kraus completeness failed');
  const original=exactBipartiteReduction(a), factors=ks.map(k=>mul(k,a));
  const gram=factors.map(f=>mul(f,tr(f)));
  const out=build(ks[0].length,ks[0].length,(i,j)=>sum(ks.length,k=>gram[k][i][j]));
  return {completeness,factors,out,denominator:scale*original.denominator};
}
