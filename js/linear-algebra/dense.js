// Gaussian elimination for small dense real systems.

function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite linear system arithmetic');
  return x;
}

function row(values, n = values?.length) {
  if (!(Array.isArray(values) || values instanceof Float64Array) || !n || values.length !== n) {
    throw new RangeError('Expected a non-empty square matrix and matching right-hand side');
  }
  return Array.from(values, finite);
}

/** Solve A x = b, scaling each equation by its largest coefficient before partial pivoting. */
export function solveLinear(A, b) {
  const x = row(b);
  const n = x.length;
  if (!Array.isArray(A) || A.length !== n) throw new RangeError('Expected a square matrix');
  const a = Array.from(A, (values, i) => {
    const r = row(values, n);
    const scale = r.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
    if (!scale) throw new RangeError('Singular system');
    return [...r.map(v => v / scale), finite(x[i] / scale)];
  });
  for (let k = 0; k < n; k++) {
    let pivot = k;
    for (let i = k + 1; i < n; i++) {
      if (Math.abs(a[i][k]) > Math.abs(a[pivot][k])) pivot = i;
    }
    [a[k], a[pivot]] = [a[pivot], a[k]];
    if (Math.abs(a[k][k]) <= n * Number.EPSILON) throw new RangeError('Numerically singular system');
    for (let i = k + 1; i < n; i++) {
      const factor = a[i][k] / a[k][k];
      for (let j = k + 1; j <= n; j++) a[i][j] = finite(a[i][j] - factor * a[k][j]);
    }
  }
  for (let i = n - 1; i >= 0; i--) {
    let rhs = a[i][n];
    for (let j = i + 1; j < n; j++) rhs -= a[i][j] * x[j];
    x[i] = finite(rhs / a[i][i]);
  }
  return x;
}
