// Centred differences, damped Newton and implicit vector steps. See docs/implicit.md.
import { solveLinear } from '../linear-algebra/dense.js?v=849a803734';

function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite numbers throughout');
  return x;
}

function vector(values, n = values?.length) {
  if (!(Array.isArray(values) || values instanceof Float64Array) || !n || values.length !== n) {
    throw new RangeError('Expected a non-empty vector of the required length');
  }
  return Array.from(values, finite);
}

function offset(x, i, delta) {
  const y = x.slice();
  y[i] = finite(x[i] + delta);
  return y;
}

const width = (x, power) => Number.EPSILON ** power * Math.max(1, Math.abs(x));

/** Rows are output components, columns are input coordinates. Rectangular maps are allowed. */
export function jacobian(f, point) {
  const x = vector(point);
  return derivatives(f, x, vector(f(x.slice())).length);
}

function derivatives(f, x, count) {
  const rows = Array.from({ length: count }, () => []);
  for (let j = 0; j < x.length; j++) {
    const h = width(x[j], 1/3);
    const plus = offset(x, j, h), minus = offset(x, j, -h);
    const span = plus[j] - minus[j];
    const a = vector(f(plus), rows.length), b = vector(f(minus), rows.length);
    rows.forEach((r, i) => r.push(finite((a[i] - b[i]) / span)));
  }
  return rows;
}

export function gradient(f, x) {
  return jacobian(p => [f(p)], x)[0];
}

/** Three-point diagonal and four-corner mixed second differences. */
export function hessian(f, point) {
  const x = vector(point);
  const value = p => finite(f(p.slice()));
  const centre = value(x);
  const H = x.map(() => Array(x.length));
  for (let i = 0; i < x.length; i++) {
    const h = width(x[i], 1/4);
    const a = offset(x, i, h), b = offset(x, i, -h);
    const span = a[i] - b[i];
    H[i][i] = finite(2 * ((value(a) - centre) / (a[i] - x[i]) -
      (centre - value(b)) / (x[i] - b[i])) / span);
    for (let j = 0; j < i; j++) {
      const d = width(x[j], 1/4);
      const slope = p => (value(offset(p, j, d)) - value(offset(p, j, -d))) / ((x[j] + d) - (x[j] - d));
      H[i][j] = H[j][i] = finite((slope(a) - slope(b)) / span);
    }
  }
  return H;
}

const norm = v => v.reduce((m, z) => Math.max(m, Math.abs(z)), 0);

/** Solve F(x) = 0. Return only after the infinity norm of F is within tolerance. */
export function newtonSolve(f, initial, options = {}) {
  if (!options || typeof options !== 'object' || Array.isArray(options) ||
      Object.keys(options).some(k => !['tolerance', 'maxIterations'].includes(k))) {
    throw new TypeError('Invalid Newton options');
  }
  const { tolerance = 1e-12, maxIterations = 32 } = options;
  if (finite(tolerance) <= 0 || !Number.isSafeInteger(maxIterations) || maxIterations < 1) {
    throw new RangeError('Expected positive tolerance and iteration limit');
  }
  return newton(f, vector(initial), tolerance, maxIterations, false);
}

function newton(f, initial, tolerance, maxIterations, relative) {
  let root = initial;
  const evaluate = p => vector(f(p.slice()), root.length);
  let r = evaluate(root);
  for (let iterations = 0; ; iterations++) {
    const residual = norm(r);
    const unit = relative ? Math.max(norm(initial), norm(root)) : 1;
    if (residual <= tolerance * unit) return { root, residual, iterations };
    if (iterations === maxIterations) throw new RangeError('Newton iteration limit exceeded');
    const delta = solveLinear(derivatives(evaluate, root, r.length), r);
    let scale = 1;
    for (;;) {
      const trial = root.map((x, i) => finite(x - scale * delta[i]));
      const next = evaluate(trial);
      if (norm(next) < residual) {
        root = trial;
        r = next;
        break;
      }
      if (scale <= 2 ** -24) throw new RangeError('Newton residual failed to decrease');
      scale /= 2;
    }
  }
}

// Eliminate known stages. Each row gives the weights for a stage state.
// Endpoint stages already give the new state, other methods need output weights.
const d = Math.sqrt(3) / 6;
const BE = { c: [1], a: [[1]] };
const MID = { c: [1/2], a: [[1/2]], b: [1] };
const TRAP = { c: [1], a: [[1/2]] };
const GL = { c: [1/2-d, 1/2+d], a: [[1/4, 1/4-d], [1/4+d, 1/4]], b: [1/2, 1/2] };
const RADAU = { c: [1/3, 1], a: [[5/12, -1/12], [3/4, 1/4]] };
const BDF = { c: [1], a: [[2/3]] };

function implicit(table, f, t, state, h, previous) {
  if (typeof f !== 'function') throw new TypeError('Expected a derivative function');
  const y = vector(state), n = y.length;
  const old = table === BDF ? vector(previous, n) : null;
  const end = finite(finite(t) + finite(h));
  if (h === 0) return y;
  if (end === t) throw new RangeError('Step cannot advance time');
  const times = table.c.map(c => {
    if (c === 1) return end;
    const s = finite(t + c * h);
    if (s === t || s === end) throw new RangeError('Step cannot resolve an interior stage');
    return s;
  });
  const start = table === TRAP ? vector(f(t, y.slice()), n) : null;
  const base = y.map((v, i) => finite(old ? v + (v - old[i]) / 3 : start ? v + h/2 * start[i] : v));
  const rates = z => times.map((s, j) => vector(f(s, z.slice(j*n, (j+1)*n)), n));
  const change = (row, k, i) => h * row.reduce((sum, w, j) => sum + w * k[j][i], 0);
  function residual(z) {
    const k = rates(z);
    return table.a.flatMap((row, j) => base.map((v, i) => z[j*n+i] - v - change(row, k, i)));
  }
  const { root } = newton(residual, times.flatMap(() => y), 1e-12, 32, true);
  if (!table.b) return root.slice(-n);
  const k = rates(root);
  return y.map((v, i) => finite(v + change(table.b, k, i)));
}

export const backwardEulerStep = (f, t, y, h) => implicit(BE, f, t, y, h);
export const implicitMidpointStep = (f, t, y, h) => implicit(MID, f, t, y, h);
export const trapezoidalStep = (f, t, y, h) => implicit(TRAP, f, t, y, h);
export const gaussLegendre4Step = (f, t, y, h) => implicit(GL, f, t, y, h);
export const radauIIA3Step = (f, t, y, h) => implicit(RADAU, f, t, y, h);
export const bdf2Step = (f, t, y, h, previous) => implicit(BDF, f, t, y, h, previous);
