# The radix-2 Fourier transform

A periodic signal sampled at equally spaced times can be written as a sum of rotating arrows.
In a direct transform every frequency uses all the samples. When the number of samples is a power
of two, the even and odd samples each form a smaller transform. Reusing those two results is the
idea behind the fast Fourier transform (FFT).

## Which way round?

In [`radix2Fft(samples, inverse)`](../js/analysis/radix2-fft.js) each sample is a pair
`[real, imaginary]`. The forward transform, used by default, divides by the sample count.
The inverse changes the sign of the exponent.

```math
c_k=\frac{1}{N}\sum_{j=0}^{N-1} z_j e^{-2\pi i j k /N},
\qquad z_j=\sum_{k=0}^{N-1} c_k e^{2\pi i j k/N}.
```

For instance, a unit arrow making one positive turn has only one non-zero coefficient.

```js
import { radix2Fft } from './js/analysis/index.js';

const turn = [[1, 0], [0, 1], [-1, 0], [0, -1]];
const bins = radix2Fft(turn);  // [[0, 0], [1, 0], [0, 0], [0, 0]]
const back = radix2Fft(bins, true);
```

The bins run from zero to $N-1$. For signed frequency labels use the positive Nyquist bin $N/2$
and subtract $N$ from each higher index. The [direct Fourier calculation](../js/analysis/fourier.js)
uses the same convention.

## Work and limits

Each pair of partial results $a,b$ gives $a+wb$ and $a-wb$, where $w$ supplies the rotation for
that stage. The algorithm first places the samples in bit-reversed order, then doubles the stage
length from two up to $N$. It reuses rotations within a stage and represents quarter turns exactly.
It needs $N\log_2(N)/2$ such pairs and storage proportional to $N$. The input is copied.

The length must be a power of two between 1 and 65,536. Length one is the identity.
Components must be finite, at most $10^{100}$ in magnitude on the forward pass and $2\times10^{100}$
on the inverse pass. The larger inverse range allows for rotation of a complex input. Near cancellation,
a small absolute error can be large relative to the answer. Very small products can underflow.

## How to check it

The [JavaScript tests](../tests/analysis/radix2-fft.test.mjs) compare both directions with 84
[high-precision examples](../symbolic/radix2_fft.py) and compare the forward results with a direct sum.
The tolerance for the examples is $2\times10^{-12}$ times the largest input component, with an extra
factor $N$ for the unnormalised inverse. The [Lean proofs](../lean/Radix2FFT.lean) cover exact
algebraic identities, the even and odd split under the stated twiddle relations, and bit reversal.
Compiler behaviour and floating-point roundoff lie outside those proofs.

The [Rust implementation](../rust/radix2_fft.rs) offers scalar, automatic and explicit SIMD modes.
Automatic mode checks for AVX support at run time on x86 and x86-64. From stage length four the AVX
path processes two complex pairs together. Lengths one and two use scalar arithmetic. Asking for
SIMD on an unsupported processor returns an error.

The following [benchmark](../tools/fft_benchmark.rs) measurements came with the implementation.
They are medians of 21 alternating runs after four warm-ups on an AMD EPYC 9V74 with Rust 1.101.0.
They include allocation, permutation and normalisation. Timings depend on the machine and its load.

| N | Scalar median µs | AVX median µs | Observed scalar/AVX | Max scalar–AVX absolute error | Max AVX roundtrip absolute error |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 26.910 | 21.462 | 1.254× | 0 | 2.498e−16 |
| 16,384 | 635.402 | 473.832 | 1.341× | 0 | 4.441e−16 |
| 65,536 | 3,851.196 | 2,938.574 | 1.311× | 0 | 4.996e−16 |
