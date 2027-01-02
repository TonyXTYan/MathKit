// Fixed-grid solver comparisons and stability probes. See docs/benchmark.md.
function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected a finite number');
  return x;
}

function vector(x, n = x?.length) {
  if (!(Array.isArray(x) || x instanceof Float64Array) || !n || x.length !== n) {
    throw new RangeError('Expected a non-empty vector of the specified length');
  }
  return Array.from(x, finite);
}

const norm = x => finite(x.reduce((s, a) => Math.hypot(s, a), 0));
const distance = (x, y) => norm(x.map((a, i) => a - y[i]));

/** Evaluate a one-step method on y′ = (re+i im)y for one unit step from 1. */
export function stabilityResponse(step, re, im = 0) {
  finite(re);
  finite(im);
  const f = (_t, [x, y]) => [re*x - im*y, im*x + re*y];
  const [real, imag] = vector(step(f, 0, [1, 0], 1), 2);
  return { real, imag, gain: finite(Math.hypot(real, imag)) };
}

export function convergenceOrder(coarse, fine, ratio = 2) {
  if (finite(coarse) <= 0 || finite(fine) <= 0 || finite(ratio) <= 1) {
    throw new RangeError('Expected positive errors and a refinement ratio above one');
  }
  return (Math.log(coarse) - Math.log(fine)) / Math.log(ratio);
}

/** Frobenius norm of MᵀJM − J with rows and columns ordered as (q,p). */
export function symplecticDefect(matrix) {
  const n = matrix?.length;
  if (!Array.isArray(matrix) || !n || n % 2) throw new RangeError('Expected a matrix of even order');
  const a = Array.from(matrix, row => vector(row, n)), d = n/2;
  let error = 0;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    let value = 0;
    for (let k = 0; k < d; k++) value += a[k][i]*a[d+k][j] - a[d+k][i]*a[k][j];
    error = Math.hypot(error, value - (j === i + d ? 1 : 0));
  }
  return finite(Math.SQRT2 * error);
}

/** Forward solve with a reference endpoint. Optional observe(y) returns a vector of invariants. */
export function benchmarkSolver(step, f, t, y, target, steps, exact, observe = null, reverse = false) {
  if (typeof step !== 'function' || typeof f !== 'function' || typeof reverse !== 'boolean' ||
      (observe !== null && typeof observe !== 'function') || !Number.isSafeInteger(steps) || steps <= 0) {
    throw new RangeError('Invalid solver, callback or step count');
  }
  const h = finite((finite(target) - finite(t)) / steps);
  if (!h || t+h === t || target-h === target) throw new RangeError('Unresolvable time step');
  const initial = vector(y), n = initial.length, reference = vector(exact, n);
  const base = observe && vector(observe(initial.slice()));
  const peakDrift = base ? base.map(() => 0) : [];
  let evaluations = 0, state = initial.slice();
  const counted = (s, x) => {
    evaluations++;
    return vector(f(finite(s), vector(x, n)), n);
  };
  const start = performance.now();
  for (let i = 0; i < steps; i++) {
    state = vector(step(counted, finite(t+i*h), state, h), n);
    if (base) {
      const current = vector(observe(state.slice()), base.length);
      current.forEach((v, j) => { peakDrift[j] = finite(Math.max(peakDrift[j], Math.abs(v-base[j]))); });
    }
  }
  const seconds = (performance.now() - start)/1000;
  const error = distance(state, reference), size = norm(reference);
  let reverseError = null;
  if (reverse) {
    let back = state.slice();
    for (let i = 0; i < steps; i++) back = vector(step(f, finite(target-i*h), back, -h), n);
    reverseError = distance(back, initial);
  }
  return { state, error, relativeError: size ? finite(error/size) : null,
    peakDrift, evaluations, seconds, reverseError };
}
