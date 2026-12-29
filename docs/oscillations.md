# Two experiments with periodic curves

Run the examples from the MathKit root. Each point represents the complex number x + iy.

## When does the knot close?

Compare the ratios 3:2 and 6:4. Both produce the same path. The second traces it twice
in one unit of time. For positive integer frequencies p and q the two oscillators first
repeat together after 1/gcd(p,q) cycles. A crossing alone does not establish a repeat.

```js
import { lissajous } from './js/analysis/index.js';

const curve = t => lissajous(t, 3, 2, 0.4);
const samples = Array.from({ length: 32 }, (_, j) => curve(j / 32));
```

The coordinates are sin(2πpt + phase) and sin(2πqt). Try equal frequencies and vary
the phase in radians from zero to π/2 to turn a diagonal line into a circle.

## How many epicycles does it take?

Continue with the samples above. Keep the largest coefficients first and measure
the error at a time between samples.

```js
import { fourierCoefficients, fourierPoint } from './js/analysis/index.js';

const terms = fourierCoefficients(samples);
const radius = z => Math.hypot(z.x, z.y);
terms.sort((a, b) => radius(b) - radius(a));
const target = curve(0.37);
const errors = [1, 2, 3, 4].map(n => {
  const z = fourierPoint(terms.slice(0, n), 0.37);
  return Math.hypot(z.x - target.x, z.y - target.y);
});
```

Each sine splits into two counter-rotating exponentials, so four terms (±2 and ±3)
suffice here. For other paths use equally spaced times and omit the duplicate endpoint.
The direct transform takes quadratic time and suits short sequences. It divides by the
sample count on analysis and sums without scaling on synthesis. Bin zero is the mean.
The even Nyquist bin rotates in the positive direction. Frequencies separated by the
sample count agree at every sample, so interpolation between samples can be ambiguous.
