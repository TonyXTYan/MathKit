# Real sampled spectra, filters and lock-in

Partial backend stages of #15 (signal processing) and #18 (Fourier reconstruction
and sampling). This extends, rather than duplicates, the existing normalised
[complex DFT and inverse](oscillations.md). No lab, Pages or site changes.

## Conventions and API

Samples are uniformly spaced at times j/fs, j=0,...,N−1 (no repeated endpoint).
Reference domain is 1–2048 finite real samples, |x|≤10¹⁰⁰, fs in [10⁻¹⁰⁰,10¹⁰⁰],
and transform length L with N≤L≤2048. The sample bound leaves room for mixer
products and squares in Float64. Very tiny values may still underflow; precision
is not certified. Invalid inputs are rejected. Values and frequencies must be
finite; no interpolation of missing values. JS accepts dense arrays or
Float64Array; other ports use native numeric lists/vectors/slices.

- `windowWeights(N,kind)`: rectangular or **periodic** Hann
  wⱼ=sin²(πj/N), not the symmetric N−1 convention. N=1 is defined to use [1].
- `realSpectrum(samples,fs,kind,L)`: reuses the complex DFT on windowed samples
  padded with zeros to L. Returns coherentGain = Σw/N, meanSquare = Σ(w x)²/N,
  and bins with frequency, x/y complex coefficient, amplitude and power.
  The existing coefficients cₖ = (1/L)Σ wⱼxⱼ exp(−2πikj/L).
  For k=0,...,floor(L/2), let d=1 at DC and an even Nyquist bin, otherwise d=2.
  amplitude = d |cₖ| L/Σw, power = d |cₖ|² L/N. The latter sums to the
  original-length mean-square of the windowed samples, not the unwindowed
  signal's power or a power spectral density. The shared DFT now accumulates
  complex components with compensated sums and exact cardinal roots (0, π/2,
  π and 3π/2). It does not discard small coefficients by an absolute
  threshold. For example, a rectangular DC bin for [10¹⁰⁰,1,−10¹⁰⁰] has
  amplitude 1/3 and is not rounded away by accumulator cancellation; tiny
  but normal energies such as 10⁻³⁰⁰ are retained. General non-cardinal
  trigonometric evaluations and ill-conditioned terms still have roundoff.
  The amplitude is coherent-gain
  normalised, exact in the isolated bin-centred sinusoid calibration (excluding
  overlapping images from DC/Nyquist/window). DC and Nyquist are not doubled.
  An off-bin peak can leak between bins; Hann reduces sidelobes but widens the
  main lobe. Zero padding samples the finite-window spectrum more densely
  (spacing fs/L), but true resolution remains determined by observation time
  N/fs and window, not padding.
- `aliasFrequency(f,fs)`: signed fold into (−fs/2, fs/2], including positive
  Nyquist. |f/fs|≤2³⁰. Frequencies separated by integer multiples of fs produce
  identical ideal uniform samples for the same phase; real sine/cosine signals
  can have additional sign/phase ambiguities. Machine input rounding and
  floating remainder constrain accuracy, especially at band edges. The
  Wolfram port uses the exact rational representation of stored machine
  inputs for folding and strict bound checks (see
  [SetPrecision](https://reference.wolfram.com/language/ref/SetPrecision.html)).
  Adjacent machine values on either side of Nyquist therefore retain the
  correct signed branch; this is not higher-precision input recovery.
- `lowPass(samples,alpha,initial)`: yⱼ=(1−α)yⱼ₋₁+αxⱼ. Initial value before
  sample zero defaults to 0 (explicit in Rust). α∈[10⁻¹²,1], not a continuous
  pole frequency. For a continuous first-order time constant with piecewise
  constant held inputs, α=1−exp(−1/(fs τ)), preferably computed with expm1;
  the API accepts α directly. `highPass(samples,alpha)` is the zero-state
  complement in the exact model. A rounded subtraction xⱼ−yⱼ can lose a
  small, physically meaningful residual, so the implementation tracks low
  and high states. With p=1−α it chooses the less-cancelling of two exactly
  equivalent forms: p(xⱼ−yⱼ₋₁) and p(hⱼ₋₁+(xⱼ−xⱼ₋₁)), with h₋₁=x₋₁=0.
  The choice compares the difference/sum magnitude against the sum of its
  operand magnitudes. The second form preserves long constant-input tails;
  the first preserves a small-α step down to zero. Intermediate values
  remain safely inside the bounded input/array range. These two rounded
  outputs need not add to exactly xⱼ in binary64; severe cancellation in
  both representations can still require higher precision.
- `filterResponse(alpha,f)`: cycles/sample f∈[−1/2,1/2]. H = α/[1−(1−α)e⁻ⁱ²πᶠ],
  with real/imaginary parts x/y; high-pass is 1−H. The real denominator is
  evaluated using α+2(1−α)sin²(πf) for small-frequency stability. For the
  high-pass response use its direct numerator u+iv, where u=2p sin²(πf),
  v=p sin(2πf), and r=α+u, so real and imaginary parts are
  (ur+v²)/(r²+v²) and αv/(r²+v²). For evaluation divide through by
  r² first: t=v/r, d=1+t², high real=(u/r+t²)/d, high imaginary=(α/r)t/d,
  where u/r is formed before the final multiplication by sin(πf).
  Low real=(α/r)/d and low imaginary=−high imaginary.
  This avoids both subtracting a rounded value near one and rounding
  a small numerator before its division amplifies it; for α=10⁻¹² and
  f=10⁻¹⁶² the high real part is normal despite the raw v² being subnormal. Sine/cosine reduce around the nearest exact quarter turn before converting
  to radians, preserving cardinal values and immediately adjacent machine
  frequencies. At DC the low-pass gain is 1, at Nyquist
  α/(2−α); α=1 is identity. Returns noiseGain
  = α/(2−α): the stationary variance ratio for independent zero-mean
  white-noise samples of fixed variance, not coloured noise or a finite-time
  estimate. One-sided equivalent noise bandwidth in Hz is fs noiseGain/2
  under a flat one-sided input PSD; the finite impulse energy after m samples
  is noiseGain × [1−(1−α)²ᵐ]. The step settling error relative to constant
  input b is (1−α)ᵐ(y₋₁−b).
- `lockIn(samples,f,referencePhase,alpha)`: cycles/sample and radians in
  [−π,π]. Mixers use Xⱼ=2xⱼcos θⱼ, Yⱼ=−2xⱼsin θⱼ with θⱼ=2πfj+referencePhase.
  Returns raw mixedX/mixedY, zero-initial-state filtered quadratures per sample,
  and coherent rectangular averages. Sample phase is reduced modulo one
  turn before adding the separate reference rotation. Remove the nearest
  quarter from the rounded product before adding its retained product error;
  adding the error to an entire turn can round a small nonzero residual to a
  cardinal. In particular the stored binary64 value of 1/12 has
  3f = 1/4 − 2⁻⁵⁶, not exactly 1/4. Exact cardinal phases use ideal
  sine/cosine values, and compensated sums preserve resolved
  residuals in the averages. Each quadrature has x,y,amplitude=hypot(x,y)
  and phase=atan2(y,x), defined as zero at exactly zero vector (phase near zero
  amplitude is not meaningful). If input is A cos(θ+φ) and a complete number
  of periods with nondegenerate coherent sampling is observed, coherent X,Y
  are A cos φ,A sin φ. DC and Nyquist cannot resolve both quadratures and are
  intentionally not calibrated by this rule. With detuning the finite
  coherent mean attenuates; filtered outputs retain a residual sum-frequency
  ripple and startup transient. This is not an ideal analytic-signal estimator.

```js
import { realSpectrum, aliasFrequency, lockIn, filterResponse } from '@tonyxtyan/mathkit/analysis';

const fs = 32;
const signal = Array.from({length:32}, (_,j) => 2.5*Math.cos(2*Math.PI*3*j/fs+.42));
const spectrum = realSpectrum(signal,fs,'hann',64);
const estimate = lockIn(signal,3/fs,0,.2).coherent; // amplitude 2.5, phase .42
aliasFrequency(30,32); // -2
filterResponse(.2,0); // low gain 1, high gain 0, white-noise variance gain 1/9
```

Python/Rust/Julia follow the snake_case equivalents in `python/signals.py`,
`rust/signals.rs`, `julia/signals.jl`; Rust uses Window enum and explicit
transform length, initial state. Julia/Python take string window names. Wolfram
Language uses CamelCase functions in `wolfram/Signals.wl`, optionally loaded
with `Get`. It is not required for the kit to run. Rust field names are snake
case; others follow the JS result field names.

## Verification boundaries

The [independent SymPy fixture generator](../symbolic/signals.py) evaluates
direct symbolic trigonometric sums, explicit finite convolutions rather than
the tested recursive loop, analytic transfer function, signed aliases and
coherent quadratures. The 41 cases include odd/even transforms, singleton
Hann, DC/Nyquist, off-bin leakage, zero-padding, phase and detuning, impulse,
nonzero initial state, α=1 and α=10⁻¹². Shared numeric files use 50-digit
reference evaluation converted to double; every executed port compares
with tolerance 3×10⁻¹² × max(1,|reference|). Further tests explicitly check
coherent phase, zero-padding power conservation, actual sinusoidal steady state,
tiny signed alias, bounds and finite ensemble variance. Corrective regressions
use strict relative comparisons for the accepted large-scale one-sample
high-pass response, 128-sample constant tail, small-α step-down, direct
Nyquist, noncardinal and tiny-frequency scaled response, tiny normal spectrum energy, DC and
cardinal mixer cancellation, product-rounding residuals at the four quarter
turns (both signs and adjacent sample frequencies), and adjacent-machine-value alias boundaries. The inherited Wolfram `FourierPoint`/`Lissajous` phase reduction now recovers exact stored times with `SetPrecision[t,Infinity]` before signed fractional reduction, rather than quantising onto a fixed 2⁻¹¹⁰ grid. Exact inputs retain exact trig results; numeric conversion is deferred to trig evaluation. Source fixtures include ±2⁻¹²⁰ with a nonzero projected component at amplitude 10¹⁰⁰, negative frequencies, whole-turn equivalence, the existing large-frequency case and exact rational inputs. Wolfram source fixture execution still requires an available runtime.
Exact rational adverse-scale checks supplement the 41 shared fixtures. A
separate 500-digit calculation using exact binary64 inputs checked 318
near-cardinal frequency/index combinations (1,272 signed quadrature
components across JS and Python): worst relative error for nonzero components
1.82×10⁻¹⁶, no nonzero result at exact zero. All 1024 possible
independent ±1 ten-sample noise histories at α=1/4 were enumerated, confirming
finite variance exactly to numerical tolerance; no claim about seeded random
or coloured-noise sampling distributions.

[Fourier.lean](../lean/Fourier.lean) already formalises forward analysis and
inversion assuming exact nondegenerate roots. Added an adjoint and bilinear
Parseval theorem under the same exact root-orthogonality hypotheses: conjugate
samples/phases recover the complex power identity. An integer-period alias
identity covers positive multiples (existing signed-bin alias handles negative
bin representatives). [Signals.lean](../lean/Signals.lean) formalises the actual
causal list recurrence and proves correspondence with indexed finite convolution,
zero-state complement, both direct high-pass step equivalences and its
direct and scaled complex transfer equivalence, list length/termination, constant and initial-error
geometric formula, exact ordered-rational bounded-input and settling bounds,
finite noise energy and tail, transfer denominator positivity and complex
response identity, finite coherent mixer calibration given exact orthogonality
moments (and a concrete quarter-frequency case), conjugate-bin folding,
zero-padding power scaling and conditional Hann coherent gain. These prove
exact algebra and finite bounds, not machine arithmetic or arbitrary
trigonometric evaluations, statistical independence of arbitrary inputs,
uniform floating error bounds, or convergence of general band-limited
reconstruction. The infinite noise-gain expression follows from the exact
finite tail when the stable pole magnitude is <1.

The new filter/mixer stages are linear-time, serial small-array reference
operations; the reused DFT is O(L²), not an FFT. On this x86_64 AMD EPYC 9V74
cloud CPU with Node 24.24.0, seven measurements after one warm-up of Hann
spectrum at L=64,256,1024,2048 had median 1.779, 6.820, 98.375, 424.555 ms for this corrected
compensated implementation (informational CPU measurement, not a speedup
claim). The additional reference arithmetic costs time; this is not an
interactive large-DFT performance target. No new GPU/SIMD kernel
is claimed or tested. Large-window or batched FFTs are suitable acceleration
work, and the measurements show why that is a distinct milestone. This bounded
reference stage deliberately keeps the existing DFT for transparent parity.
Higher-order/highly selective band-pass/notch filters, seeded coloured noise,
time-frequency/STFT and interpolation/bandlimited sampling error, 2D and
Laplace ROC/inversion, streaming, FFT/GPU/SIMD and visual UI remain unfinished.

## Reproduce

```sh
npm test
python3 -m unittest discover -s tests -p 'test_*.py'
python3 symbolic/signals.py
rustc --test rust/signals.rs -o /tmp/mathkit-signals && /tmp/mathkit-signals
julia --startup-file=no tests/signals.jl
lean lean/Fourier.lean
lean lean/Signals.lean
# Optional licensed Wolfram runtime:
wolframscript -file tests/signals.wl
```

No dependency pins or build architecture changed. Local runtime versions:
Node 24.24.0, Python 3.12.16, SymPy 1.14.0, Rust 1.101.0, Julia 1.11.7, Lean
4.36.0 (the pinned mathematical-physics toolchain). Wolfram runtime absent:
port and fixture runner are supplied but explicitly unrun.

The final full local suites passed: Node 75, Python 38, Rust 38 executions
(33 distinct, including five existing Fourier tests reused inside the new
Rust module), Julia 523 assertions. All nine Lean modules compiled; 38 new
theorems across Signals and Fourier (52 axiom checks including the existing
Fourier theorems) used only standard Lean axioms or none, no sorryAx.
