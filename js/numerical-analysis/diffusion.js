// Centred second differences, a constant scalar diffusivity, periodic axes.
// The eigenvalue of the spatial operator is minus the rate. See docs/diffusion.md.
function positive(x) {
  if (!Number.isFinite(x) || x <= 0) throw new RangeError('Expected a finite positive number');
  return x;
}

/** Spectrum and sharp forward Euler step limit on a rectangular grid. */
export function periodicDiffusion(shape, spacing, diffusivity) {
  positive(diffusivity);
  if (!Array.isArray(shape) || !shape.length || !Array.isArray(spacing) || spacing.length !== shape.length) {
    throw new RangeError('Specify one spacing per periodic axis');
  }
  const sizes = [...shape];
  // Keep D/h² until the mode is known. On an odd grid the maximum can
  // fit in a double even when the even-grid bound 4D/h² would overflow.
  const weights = sizes.map((n, i) => {
    if (!Number.isSafeInteger(n) || n < 2) throw new RangeError('Each axis needs at least two cells');
    const h = positive(spacing[i]);
    return positive(diffusivity / h / h);
  });
  function rate(mode) {
    if (!Array.isArray(mode) || mode.length !== sizes.length) throw new RangeError('Wrong mode dimension');
    let sum = 0;
    for (let i = 0; i < sizes.length; i++) {
      const k = mode[i], n = sizes[i];
      if (!Number.isSafeInteger(k) || k < 0 || k >= n) throw new RangeError('Mode outside the grid');
      // Fold conjugate pairs before taking the sine, including near the zero mode.
      if (k) sum += positive(weights[i] * (4 * Math.sin(Math.PI * (Math.min(k, n - k) / n)) ** 2));
    }
    if (!Number.isFinite(sum)) throw new RangeError('Decay rate overflows');
    return sum;
  }
  const fastest = sizes.map(n => Math.floor(n / 2));
  const maxRate = rate(fastest), maxStep = diffusionStepLimit(maxRate);
  return { rate, fastest, maxRate, maxStep };
}

/** Largest stable modal step for the maximum decay rate on the grid. */
export function diffusionStepLimit(maxRate, method = 'euler') {
  positive(maxRate);
  switch (method) {
    case 'euler':
    case 'heun': return positive(2 / maxRate);
    // Positive root of x³ - 4x² + 12x - 24, rounded to binary64.
    case 'rk4': return positive(2.785293563405282 / maxRate);
    default: throw new RangeError('Expected euler, heun or rk4');
  }
}

/** Signed factor multiplying a Fourier coefficient in one explicit step. */
export function diffusionGain(rate, step, method = 'euler') {
  if (!(Number.isFinite(step) && rate >= 0 && step >= 0 && Number.isFinite(rate) && Number.isFinite(step * rate))) {
    throw new RangeError('Expected a non-negative rate and step with a finite product');
  }
  const x = step * rate;
  switch (method) {
    case 'euler': return 1 - x;
    case 'heun': return positive(1 + x * (x / 2 - 1));
    case 'rk4': return positive(1 + x * (x * (0.5 + x * ((x - 4) / 24)) - 1));
    default: throw new RangeError('Expected euler, heun or rk4');
  }
}

/**
 * Forward Euler on a periodic grid of any dimension, stable or not: the values after `count` steps.
 * `values` holds the cells in one list, with the last axis running fastest. `out` may be the array to write to, `values` itself included.
 */
export function eulerDiffusion(values, shape, spacing, diffusivity, step, count = 1, out = new Float64Array(values.length)) {
  periodicDiffusion(shape, spacing, diffusivity); // refuses a grid that it can't use
  if (!(Number.isFinite(step) && step >= 0)) throw new RangeError('Expected a non-negative step');
  if (!Number.isSafeInteger(count) || count < 0) throw new RangeError('Expected a whole number of steps');
  const cells = shape.reduce((product, n) => product * n, 1);
  if (values.length !== cells || out.length !== cells) throw new RangeError('Expected one value for each cell');
  // A finite step on a rescaled grid need not have a representable step * D.
  const weights = spacing.map(h => diffusivity / h / h);
  const shares = weights.map(weight => step * weight);
  let now = Float64Array.from(values), next = new Float64Array(cells);
  for (let i = 0; i < count; i++) {
    next.set(now);
    let stride = cells;
    shape.forEach((n, axis) => {
      const around = stride, share = shares[axis]; // the cells of a whole turn along this axis
      const split = share < 2 ** -1022 || !Number.isFinite(share);
      const small = Math.min(step, weights[axis]), large = Math.max(step, weights[axis]);
      stride /= n;
      for (let at = 0; at < cells; at++) {
        const place = Math.floor(at / stride) % n;
        const after = place === n - 1 ? at + stride - around : at + stride, before = place ? at - stride : at - stride + around;
        const left = now[before], middle = now[at], right = now[after];
        if (left === middle && right === middle) continue;
        const delta = (left - middle) + (right - middle);
        // A tiny or huge share can still give a finite change of temperature.
        let inc = share * delta;
        if (split) inc = Math.abs(delta) > 1 ? (small * delta) * large : (large * delta) * small;
        const updated = next[at] + inc;
        if (!Number.isFinite(updated)) {
          // The difference can be four times as large as the largest input.
          next[at] = 4 * (next[at] / 4 + share * (left / 4 - middle / 2 + right / 4));
        } else {
          next[at] = updated;
        }
      }
    });
    [now, next] = [next, now];
  }
  if (!now.every(Number.isFinite)) throw new RangeError('The values are not finite');
  out.set(now);
  return out;
}
