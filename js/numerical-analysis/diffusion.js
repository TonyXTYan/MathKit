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
