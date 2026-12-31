# Filtered backprojection

The [tomography lab](tomography.md) builds a picture from line integrals. Simply spreading the raw
integrals back along their rays would blur the image. A ramp filter compensates by giving higher
frequencies more weight. The result depends on both the angular coverage and the detector spacing.

## A small example

```js
import { diskParallelSinogram, parallelFilteredBackprojection } from './js/analysis/index.js';

const discs = [[0, 0, 0.4, 1]];   // centre x and y, radius, density
const data = diskParallelSinogram(discs, 128, 64, 1);
const result = parallelFilteredBackprojection(data.projections, 1, 48, 0.6);
```

This places 128 detectors in a span of two length units, takes 64 views over a half turn and
reconstructs 48 by 48 pixels in a square of side 1.2. The row index of `result.image` increases
with the mathematical $y$ coordinate. Draw the last row at the top.

## Rays and detectors

With detector half-range $H$, detector count $D$, angular span $A$ in radians and $M$ projections,
the samples lie at bin centres,

```math
\Delta=2H/D,\qquad t_j=(j-(D-1)/2)\Delta,\qquad \theta_i=(i+1/2)A/M.
```

At angle $\theta$ the unit normal is $n=(\cos\theta,\sin\theta)$. For each disc with centre $c$,
radius $r$ and signed density $a$, set $d=|t-c\cdot n|$. When $d<r$ the line integral is
$2a\sqrt{(r-d)(r+d)}$. Otherwise it is zero. The factored form reduces cancellation near a tangent.
`nearTangentCount` counts comparisons within $64\epsilon H$ of tangency, with $\epsilon$ the
binary64 machine epsilon. It warns about sensitivity to rounding.

## Filtering a row

Frequency is measured in cycles per unit length. [`rampFilteredProjection`](../js/analysis/euclidean-fbp.js)
pads the row on the right with zeros to a length $P$ of two or four times $D$. It takes a
[normalised FFT](radix2-fft.md), multiplies bin $k$ by a real weight and inverts the transform.
Only the first $D$ values are kept. For $b=\min(k,P-k)$ the weights are

```math
w_{\mathrm{ramp}}=\frac{b}{P\Delta},\qquad
w_{\mathrm{Hann}}=w_{\mathrm{ramp}}\frac{1+\cos(2\pi b/P)}{2}.
```

Both filters remove the constant bin. The Hann window also removes the Nyquist bin.
A tapered response softens fine detail as well as reducing high-frequency ripples.

## Spreading a projection back

At a pixel $x$, interpolate each filtered row $q_i$ linearly at $x\cdot n_i$, then add the results,

```math
f_{\mathrm{grid}}(x)=\frac{A}{M}\sum_{i=0}^{M-1}q_i(x\cdot n_i).
```

The library uses compensated addition. For $A=\pi$ each parallel direction occurs once.
A shorter span leaves some directions out. The weight stays $A/M$ because the missing directions
were never observed.

## Valid inputs and precision

- Use a power of two from 8 to 256 detectors and 2 to 128 views. The detector half-range is between
  $10^{-3}$ and $10^3$. The angle span lies between $\pi/16$ and $\pi$.
- Supply up to 16 discs. Each radius is at least $H/1024$ and the centre distance plus the radius
  is at most $0.8H$. Non-zero densities have magnitudes between $10^{-50}$ and $10^{50}$.
  Non-zero line integrals must have magnitudes between $10^{-100}$ and $10^{60}$.
- The image is square with $N$ from 8 to 128, and half-extent $E$ from $H/1024$ to $H$.
  Every pixel centre must project inside the sampled interval. The code checks
  $E(1-1/N)\sqrt{2}\leq t_{D-1}(1-64\epsilon)$ before interpolating.

An excessive imaginary residue after inverse filtering stops the calculation. The output includes
the actual angles, detector centres, filtered rows, FFT length and a scale-based `roundoffIndicator`.
`relativeResolved` flags magnitudes above 1,024 times that indicator. This heuristic gives no rigorous
error bound. Sampling, truncation and missing views can dominate roundoff.

## Checks

The [independent calculation](../symbolic/euclidean_fbp.py) uses NumPy, high-precision direct sums
and SymPy identities. The [JavaScript checks](../tests/analysis/euclidean-fbp.test.mjs) use the
[shared examples](../tests/fixtures/euclidean-fbp.tsv) with a scale-relative tolerance of
$2\times10^{-12}$. The [Lean proofs](../lean/EuclideanFBP.lean) cover identities for the chord,
frequency bins, linear interpolation and angular sum in exact arithmetic. They make no claim of
convergence for a sampled reconstruction.

In [Rust](../rust/euclidean_fbp.rs) the FFT can use AVX while the interpolation stays scalar.
The following [measurements](../tools/fbp_benchmark.rs) came with the implementation. They cover
the full filter and reconstruction of two discs with a Hann window, excluding sinogram generation.
Times are medians of nine alternating runs after three warm-ups on an AMD EPYC 9V74 with Rust 1.85.1.

| D / M / image N / padding | Scalar ms | AVX ms | observed ratio |
| --- | ---: | ---: | ---: |
| 64 / 32 / 32 / 2 | 1.044538 | .995574 | 1.0492x |
| 128 / 64 / 64 / 2 | 6.693722 | 6.367379 | 1.0513x |
| 256 / 128 / 32 / 4 | 20.310243 | 17.663085 | 1.1499x |
