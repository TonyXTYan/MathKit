// Scalar algorithms on explicit finite grids; see docs/polynomial-calculus.md.
function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite real numbers throughout');
  return x;
}
function vector(a) {
  if (!Array.isArray(a) || !a.length) throw new RangeError('Expected a non-empty array');
  return Array.from(a, finite);
}
function nodes(x) {
  x = vector(x);
  if (x.length > 512 || new Set(x).size !== x.length)
    throw new RangeError('Expected at most 512 distinct interpolation nodes');
  return x;
}

/** Newton divided differences in the supplied node order. */
export function newtonCoefficients(x, y) {
  x = nodes(x); const c = vector(y);
  if (x.length !== c.length) throw new RangeError('Expected one value per node');
  for (let order = 1; order < x.length; order++) {
    for (let i = x.length - 1; i >= order; i--) {
      const span = finite(x[i]-x[i-order]);
      c[i] = finite((c[i]-c[i-1])/span);
    }
  }
  return c;
}

export function evaluateNewton(x, c, t) {
  x = nodes(x); c = vector(c); t = finite(t);
  if (x.length !== c.length) throw new RangeError('Expected one coefficient per node');
  let p = c[c.length-1];
  for (let i = c.length-2; i >= 0; i--) p = finite(p*finite(t-x[i])+c[i]);
  return p;
}

function quadrature(f, lo, hi, n, simpson) {
  if (typeof f !== 'function' || !Number.isSafeInteger(n) || n < 1 || n > 1_000_000 || (simpson && n%2))
    throw new RangeError('Expected a function and 1–1000000 panels (even for Simpson)');
  lo = finite(lo); hi = finite(hi);
  if (lo === hi) return 0;
  const sign = lo < hi ? 1 : -1;
  if (sign < 0) [lo, hi] = [hi, lo];
  const width = finite(hi-lo), h = width/n;
  if (h === 0) throw new RangeError('Grid spacing is unresolved');
  let sum = 0, correction = 0, previous = lo;
  for (let i = 0; i <= n; i++) {
    const x = i === n ? hi : finite(lo+i*h);
    if (i > 0 && !(x > previous && x <= hi &&
        Math.abs((x-previous)/h-1) <= 1e-8))
      throw new RangeError('Grid spacing is unresolved or materially unequal');
    previous = x;
    // Sum a weighted average first, to avoid overflowing n large function values.
    const w = simpson ? ((i === 0 || i === n ? 1 : i%2 ? 4 : 2)/(3*n))
                      : ((i === 0 || i === n ? 0.5 : 1)/n);
    const value = finite(f(x)), weighted = finite(w*value);
    // Later multiplication by a wide interval could amplify a lost term.
    if (value !== 0 && Math.abs(weighted) < 2**-1022)
      throw new RangeError('Weighted quadrature term is under-resolved');
    const term = finite(weighted-correction), next = finite(sum+term);
    correction = finite((next-sum)-term);
    sum = next;
  }
  return finite(sign*(width*sum));
}

/** Composite trapezoid rule, n equal intervals. */
export function trapezoid(f, lo, hi, n) { return quadrature(f, lo, hi, n, false); }

/** Composite Simpson rule, n equal intervals, n even. */
export function simpson(f, lo, hi, n) { return quadrature(f, lo, hi, n, true); }
