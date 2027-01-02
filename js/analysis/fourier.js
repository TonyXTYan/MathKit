// Planar signals z = x + iy. Time is measured in cycles, phase in radians.
const tau = 2 * Math.PI;

function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected a finite number');
  return x;
}

function frequency(k) {
  if (!Number.isSafeInteger(k)) throw new RangeError('Expected an integer frequency');
  return k;
}

// Split x into two halves of at most 26 bits each, so that products of halves are exact.
function halves(x) {
  const c = 134217729 * x, high = c - (c - x); // 2^27 + 1
  return [high, x - high];
}

// The phase k t in cycles, less whole turns. A large product has no fractional bits left once it is
// rounded, so add back its rounding error, found by Dekker's product.
function angle(k, t) {
  const f = t % 1, product = frequency(k) * f;
  const [a, b] = halves(k), [c, d] = halves(f);
  const error = b * d - (((product - a * c) - b * c) - a * d);
  return tau * ((product % 1) + error);
}

/** One closed Lissajous curve. Negative counts reverse the corresponding oscillator. */
export function lissajous(t, p, q, phase = 0) {
  finite(t);
  return { x: Math.sin(angle(p, t) + finite(phase)), y: Math.sin(angle(q, t)) };
}

/**
 * Direct complex DFT for small, evenly spaced sample sets, omitting the repeated endpoint.
 * c_k = (1/N) Σ z_j exp(−2πi kj/N). The even Nyquist bin is assigned positive frequency.
 */
export function fourierCoefficients(samples) {
  if (!Array.isArray(samples) || !samples.length) throw new RangeError('Expected at least one sample');
  const n = samples.length;
  for (const point of samples) {
    finite(point?.x);
    finite(point?.y);
  }
  return Array.from({ length: n }, (_, bin) => {
    const k = bin <= n / 2 ? bin : bin - n;
    let x = 0, y = 0;
    for (let j = 0; j < n; j++) {
      const a = tau * ((k * j) % n) / n;
      const c = Math.cos(a), s = Math.sin(a);
      const point = samples[j];
      x += point.x * c + point.y * s;
      y += point.y * c - point.x * s;
    }
    return { k, x: finite(x / n), y: finite(y / n) };
  });
}

/** Sum the supplied rotating vectors at t. Any subset gives a partial reconstruction. */
export function fourierPoint(terms, t) {
  finite(t);
  let x = 0, y = 0;
  for (const term of terms) {
    const a = angle(term?.k, t);
    const c = Math.cos(a), s = Math.sin(a);
    x += finite(term.x) * c - finite(term.y) * s;
    y += term.y * c + term.x * s;
  }
  return { x: finite(x), y: finite(y) };
}
