// Explicit vector methods for y′ = f(t, y). Each tableau stores c, strictly lower
// rows of A, the advancing weights and (for embedded pairs) the lower-order weights.
const EULER = {
  c: [0], a: [[]],
  high: [1],
  low: [],
};

const HEUN = {
  c: [0, 1], a: [[], [1]],
  high: [1/2, 1/2],
  low: [],
};

const RALSTON = {
  c: [0, 2/3], a: [[], [2/3]],
  high: [1/4, 3/4],
  low: [],
};

const DOPRI5 = {
  c: [0, 1/5, 3/10, 4/5, 8/9, 1, 1], a: [
    [],
    [1/5],
    [3/40, 9/40],
    [44/45, -56/15, 32/9],
    [19372/6561, -25360/2187, 64448/6561, -212/729],
    [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656],
    [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84],
  ],
  high: [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0],
  low: [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40],
};

const RKF45 = {
  c: [0, 1/4, 3/8, 12/13, 1, 1/2], a: [
    [],
    [1/4],
    [3/32, 9/32],
    [1932/2197, -7200/2197, 7296/2197],
    [439/216, -8, 3680/513, -845/4104],
    [-8/27, 2, -3544/2565, 1859/4104, -11/40],
  ],
  high: [16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55],
  low: [25/216, 0, 1408/2565, 2197/4104, -1/5, 0],
};

function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite numbers throughout the step');
  return x;
}

function vector(values, n = values?.length) {
  if (!(Array.isArray(values) || values instanceof Float64Array) || !n || values.length !== n) {
    throw new RangeError('Expected a non-empty vector matching the state');
  }
  return Array.from(values, finite);
}

function stageTime(t, h, end, c) {
  if (c === 0) return t;
  if (c === 1) return end;
  const s = finite(t + c * h);
  if (s === t || s === end) throw new RangeError('Step cannot resolve an interior stage');
  return s;
}

function rungeKutta(f, t, y, h, end, table) {
  const slopes = [];
  const increment = row => y.map((_, i) =>
    finite(h * row.reduce((sum, a, j) => sum + a * slopes[j][i], 0)));
  const shifted = row => increment(row).map((v, i) => finite(y[i] + v));
  for (const [j, row] of table.a.entries()) {
    const time = stageTime(t, h, end, table.c[j]);
    slopes.push(vector(f(time, shifted(row)), y.length));
  }
  const error = table.low.map((b, i) => table.high[i] - b);
  return [shifted(table.high), error.length ? increment(error) : []];
}

function fixed(f, t, state, h, table) {
  if (typeof f !== 'function') throw new TypeError('Expected a derivative function');
  const y = vector(state);
  const end = finite(finite(t) + finite(h));
  if (h === 0) return y;
  if (end === t) throw new RangeError('Step cannot advance time');
  return rungeKutta(f, t, y, h, end, table)[0];
}

export const eulerStep = (f, t, y, h) => fixed(f, t, y, h, EULER);
export const heunStep = (f, t, y, h) => fixed(f, t, y, h, HEUN);
export const ralstonStep = (f, t, y, h) => fixed(f, t, y, h, RALSTON);

// Fixed-depth Bulirsch–Stoer. Work with increments to retain small differences.
function extrapolate(f, t, y, h, end) {
  const shifted = z => z.map((v, i) => finite(y[i] + v));
  const first = vector(f(t, y.slice()), y.length);
  function midpoint(n) {
    const d = h / n;
    let left = y.map(() => 0);
    let right = first.map(v => d * v);
    for (let j = 1; j < n; j++) {
      const slope = vector(f(stageTime(t, h, end, j / n), shifted(right)), y.length);
      [left, right] = [right, left.map((v, i) => v + 2 * d * slope[i])];
    }
    const last = vector(f(end, shifted(right)), y.length);
    return left.map((v, i) => v / 2 + right[i] / 2 + d * last[i] / 2);
  }
  const a = midpoint(2), b = midpoint(4), c = midpoint(6);
  const low = c.map((v, i) => v + (v - b[i]) * 4 / 5);
  const error = low.map((v, i) => finite((v - (b[i] + (b[i] - a[i]) / 3)) / 8));
  return [shifted(low.map((v, i) => v + error[i])), error];
}

/** Integrate to target in either direction. initialStep is a positive magnitude. */
export function integrateAdaptive(f, t, state, target, options = {}) {
  if (typeof f !== 'function') throw new TypeError('Expected a derivative function');
  if (!options || typeof options !== 'object' || Array.isArray(options) ||
      Object.keys(options).some(k => !['method', 'initialStep', 'atol', 'rtol', 'maxSteps'].includes(k))) {
    throw new TypeError('Invalid adaptive options');
  }
  const { method = 'dopri5', initialStep, atol = 1e-9, rtol = 1e-6, maxSteps = 10000 } = options;
  if (!['dopri5', 'rkf45', 'bs'].includes(method) || finite(atol) <= 0 || finite(rtol) < 0 ||
      !Number.isSafeInteger(maxSteps) || maxSteps < 1 || (initialStep !== undefined && finite(initialStep) <= 0)) {
    throw new RangeError('Invalid method, tolerances or step limits');
  }
  let y = vector(state);
  const span = finite(finite(target) - finite(t));
  let size = initialStep ?? Math.abs(span);
  let accepted = 0, rejected = 0;
  while (t !== target) {
    if (accepted + rejected >= maxSteps) throw new RangeError('Step attempt limit exceeded');
    const remaining = target - t;
    const h = Math.sign(span) * Math.min(size, Math.abs(remaining));
    const end = h === remaining ? target : t + h;
    if (end === t) throw new RangeError('Step cannot advance time');
    const [next, error] = method === 'bs' ? extrapolate(f, t, y, h, end)
      : rungeKutta(f, t, y, h, end, method === 'dopri5' ? DOPRI5 : RKF45);
    let norm = 0;
    for (let i = 0; i < y.length; i++) {
      const scale = finite(atol + rtol * Math.max(Math.abs(y[i]), Math.abs(next[i])));
      norm = Math.max(norm, Math.abs(error[i]) / scale);
    }
    if (norm <= 1) {
      y = next;
      t = end;
      accepted++;
    } else {
      rejected++;
    }
    const factor = norm === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * norm ** -0.2));
    size = Math.abs(h) * factor;
  }
  return { time: target, state: y, accepted, rejected };
}
