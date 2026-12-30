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
  const weights = sizes.map((n, i) => {
    if (!Number.isSafeInteger(n) || n < 2) throw new RangeError('Each axis needs at least two cells');
    const h = positive(spacing[i]);
    return positive(diffusivity / h / h * 4);
  });
  function rate(mode) {
    if (!Array.isArray(mode) || mode.length !== sizes.length) throw new RangeError('Wrong mode dimension');
    let sum = 0;
    for (let i = 0; i < sizes.length; i++) {
      const k = mode[i], n = sizes[i];
      if (!Number.isSafeInteger(k) || k < 0 || k >= n) throw new RangeError('Mode outside the grid');
      // Fold conjugate pairs before taking the sine, including near the zero mode.
      if (k) sum += positive(weights[i] * Math.sin(Math.PI * (Math.min(k, n - k) / n)) ** 2);
    }
    if (!Number.isFinite(sum)) throw new RangeError('Decay rate overflows');
    return sum;
  }
  const fastest = sizes.map(n => Math.floor(n / 2));
  const maxRate = rate(fastest), maxStep = positive(2 / maxRate);
  return { rate, fastest, maxRate, maxStep };
}

/** One Euler step multiplies a Fourier coefficient by this signed factor. */
export function diffusionGain(rate, step) {
  if (!(Number.isFinite(step) && rate >= 0 && step >= 0 && Number.isFinite(rate) && Number.isFinite(step * rate))) {
    throw new RangeError('Expected a non-negative rate and step with a finite product');
  }
  return 1 - step * rate;
}

function ring(values, spacing, diffusivity) {
  if (!Array.isArray(values) || !values.every(Number.isFinite)) throw new RangeError('Expected an array of finite values');
  return periodicDiffusion([values.length], [spacing], diffusivity);
}
const finite = values => {
  if (!values.every(Number.isFinite)) throw new RangeError('The values overflow');
  return values;
};

/** Forward Euler on one periodic axis: the values after `count` steps, stable or not. */
export function eulerDiffusion(values, spacing, diffusivity, step, count = 1) {
  ring(values, spacing, diffusivity);
  if (!Number.isFinite(step) || step < 0) throw new RangeError('Expected a non-negative step');
  if (!Number.isSafeInteger(count) || count < 0) throw new RangeError('Expected a whole number of steps');
  const n = values.length, share = step * diffusivity / spacing / spacing;
  let now = [...values];
  for (let i = 0; i < count; i++) now = now.map((a, j) => a + share * (now[(j + 1) % n] - 2 * a + now[(j + n - 1) % n]));
  return finite(now);
}

/** The same grid with exact time: each cosine and sine fades as exp(−rate × time). */
export function exactDiffusion(values, spacing, diffusivity, time) {
  const grid = ring(values, spacing, diffusivity), n = values.length;
  if (!Number.isFinite(time) || time < 0) throw new RangeError('Expected a non-negative time');
  const fade = values.map((_, k) => Math.exp(-grid.rate([k]) * time));
  // What a unit of heat in one cell becomes, by distance round the ring.
  const spread = values.map((_, d) => fade.reduce((sum, f, k) => sum + f * Math.cos(2 * Math.PI * (k * d % n) / n), 0) / n);
  return finite(values.map((_, j) => values.reduce((sum, a, m) => sum + a * spread[(j - m + n) % n], 0)));
}
