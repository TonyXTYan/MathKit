// Coefficients are ascending: p(x) = a[0] + a[1] x + ... .
function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite real numbers throughout');
  return x;
}
function coefficients(a) {
  if (!Array.isArray(a) || a.length === 0) throw new RangeError('Expected a non-empty coefficient array');
  return Array.from(a, finite); // Array.from also rejects sparse arrays.
}

export function polynomialValue(a, x) {
  a = coefficients(a); x = finite(x);
  let p = 0;
  for (let i = a.length - 1; i >= 0; i--) p = finite(x*p + a[i]);
  return p;
}

/** Evaluate p, p' and p'' by differentiating the nested Horner form. */
export function polynomialJet(a, x) {
  a = coefficients(a); x = finite(x);
  let value = 0, first = 0, second = 0;
  for (let i = a.length - 1; i >= 0; i--) {
    second = finite(x*second + 2*first);
    first = finite(x*first + value);
    value = finite(x*value + a[i]);
  }
  return { value, first, second };
}

export function derivativeCoefficients(a) {
  a = coefficients(a);
  return a.length === 1 ? [0] : a.slice(1).map((v, i) => finite((i+1)*v));
}

export function antiderivativeCoefficients(a) {
  return [0, ...coefficients(a).map((v, i) => {
    const c = v/(i+1);
    // A tiny normalised coefficient can be amplified on a wide interval.
    // Do not silently lose bits (or all information) in this division.
    if (i > 0 && v !== 0 && Math.abs(c) < 2**-1022)
      throw new RangeError('Primitive coefficient is under-resolved');
    return c;
  })];
}

/** Signed polynomial integral, via a Horner divided difference of the primitive. */
export function polynomialIntegral(a, lo, hi) {
  a = coefficients(a); lo = finite(lo); hi = finite(hi);
  if (lo === hi) return 0;
  const width = finite(hi-lo), c = antiderivativeCoefficients(a);
  let p = 0, q = 0;
  // q is the divided difference (P(hi)-P(lo))/(hi-lo) of the current tail.
  for (let i = c.length-1; i >= 0; i--) {
    q = finite(lo*q + p);
    if (i > 0) p = finite(hi*p + c[i]);
  }
  return finite(width*q);
}
