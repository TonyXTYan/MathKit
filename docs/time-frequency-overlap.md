# Discrete time-frequency analysis, overlap-add and convolution

Depth pass B1 for #18/#46; bounded reusable numerical backend only.
**Stacked on #136 exact cddf4953e9f9a70f68df28215dc168a7e42747ff.**
Merge #136 first, retarget this draft and rerun full integration and
independent review. No UI/Pages or automatic promotion. Reuses actual
[radix-2 FFT](radix2-fft.md) and native main direct Fourier references;
no duplicate DFT/FFT. #102 sampled single-window spectra/lock-in and
#114 exact Haar remain separate, no unmerged imports. Periodic Hann
convention matches #102; the window helper here is local to the
bounded STFT API until shared integration. Continuous transforms,
sinc reconstruction, generalized wavelets and complex input STFT
are outside this slice.

[JavaScript](../js/analysis/time-frequency.js),
[Python](../python/time_frequency.py),
[Rust](../rust/time_frequency.rs),
[Julia](../julia/time_frequency.jl),
[Wolfram](../wolfram/TimeFrequency.wl).
JS camel case, Python/Rust/Julia snake case, WL Pascal case.
Rust uses typed StftConfig with Window/Boundary/Backend enums and
structured plan data; other ports positional inputs. Original FFT
and Fourier APIs unchanged.

## Analysis contract

stft(samples,L,hop,F=L,fs=1,kind="hann",boundary="zero",center=true).
Real one-dimensional samples x_j at j/fs seconds (no repeated endpoint).
1…16,384 samples, finite binary64 magnitude ≤1e100, nonzero ≥1e−150.
Validate typed scalars before converting to binary64; Julia integer
lengths converted only after bounded range checks (no typemin/unsigned
overflow). Window L=1…2048; hop=1…4096 (may exceed L to study gaps);
L≤F≤4096, arbitrary nonpower F≤256 for existing direct fallback.
fs in [1e−12,1e12] Hz. Forward frame count×F≤262,144 cells to bound
allocations. No sample interpolation or hidden padding.
Windows: rectangular; periodic Hann sin²(πj/L); periodic Hamming
0.08+0.92 sin²(πj/L). L=1 uses [1] for all kinds. Periodic not
symmetric-endpoint N−1 window.

Frame start offsets in sample indices:
- "valid" (center false only): 0,H,...≤N−L, reject empty plan.
  No padding, trailing uncovered samples possible.
- "zero" center false: 0,H,...≤N−1, zero outside original signal.
- "zero" center true: start −floor(L/2), step H, through anchor
  ceil((N−1)/H)H; zero outside original signal. For even L the
  geometric midpoint is half a sample earlier than the anchor.
Return both integer starts and times=(start+(L−1)/2)/fs, geometric
midpoint seconds (possibly outside original time interval). Do not
conflate frame start or center with phase convention. Transform
phase is local j=0 at the start of each frame; no global time phase
rotation. Pad the windowed L samples to F by trailing zeros.

Full complex coefficient c_k=(1/F) Σ_j w_j x_(start+j) exp(−2πijk/F),
stored bins k=0,…,F−1. FFT uses #136 and direct nonpower uses the
existing normalized main FourierCoefficients; inverse by FFT or
conjugation of the normalized direct transform times F. For real
inputs enforce exact stored Hermitian pairs by averaging conjugate
bins; recompute real DC and even Nyquist via compensated signed
sum instead of losing small cardinal residuals. No blanket
componentwise error claim for cancellation, tiny bins or subnormal
derived values; noncardinal direct fallback still inherits main
trigonometric/summation error. #102's separate spectrum-specific
direct corrections are not silently incorporated.

## Power and density

Let W=Σ w² (positive), d=1 at DC and positive even-F Nyquist,
d=2 otherwise on bins k=0…floor(F/2). Return frequency k fs/F,
binWidthHz=fs/F, full frames, one-sided power and density per frame.
Power = d F |c_k|²/W; density = power/(fs/F) = d F² |c_k|²/(fs W),
in signal-units squared and signal-units squared/Hz respectively.
Evaluate scaled amplitude before squaring and density separately
to avoid a tiny raw square or power underflow being amplified
later. Parseval in exact arithmetic: sum(power) = Σ(w x)²/W,
and sum(density) × fs/F equals the same weighted mean square.
It is window-energy-normalized, **not** #102's windowed
original-length mean square Σ(w x)²/L, and not coherent-bin
amplitude calibration. Window changes both leakage and noise
bandwidth. Trailing zero padding changes bin spacing, not true
resolution, which depends on observation L/fs and window.
Even Nyquist and DC never doubled, odd final bin is paired.

## Weighted inverse

inverseStft(frames,n,L,hop,F,fs,kind,boundary,center) recomputes
schedule and windows; does not trust supplied metadata. Require
exact frame count and F complex pairs per frame, finite components
≤2e100 and exact stored Hermitian pairs, including real endpoints.
Reject malformed/edited non-Hermitian input; after inverse reject
non-negligible imaginary residual (>1e−10 frame max component).
Normalized forward/unscaled inverse gives real windowed y_f,j.
Compute numerator A_i=Σ_f w_j y_f,j (compensated), coverage
D_i=Σ_f w_j² for j=i−start inside original signal and window.
Return samples=A_i/D_i and coverage, minCoverage/maxCoverage.
Reject if any sample uncovered or D_min≤1e−12 D_max
(including zero maximum). This is explicit conservative practical
conditioning policy, not a proof of a backward-error bound; no
fake zero-fill at a Hann boundary or uncovered tail. Overlap-add
normalizes actual varying coverage; no constant-overlap-add
assumption. For edited spectra, synthesis discards transform tail
beyond L and is weighted reconstruction, not a promise of
re-analysis consistency. Roundtrip assessed norm-scaled, not
relative error for every tiny sample in extreme cancelling frames.
For inverse of supplied spectra, even rare infinities/nonreal
residuals reject; no signal interpolation.

## Linear/circular convolution

linearConvolution(a,b), circularConvolution(a,b): each real input
length 1…4096 and same finite sample bounds. Linear output length
N+M−1, trailing zeros to next power of two ≤8192; circular equal
length, power2 or bounded direct fallback n≤256. Independently
scale each input by maxabs (one for zero), multiply normalized
spectra with **F** factor because forward includes 1/F, then
unscaled conjugate inverse; multiply by combined physical scale
once. This is ordinary discrete convolution without dt factor;
a quadrature of a continuous convolution requires explicit sample
interval factor and hypotheses.

For bounded product count N×M≤65,536 also compute physical-unit
compensated direct reference over exactly contributing index
pairs (total N×M products, no quadratic scan for asymmetric
lengths). Replace only a component whose direct value disagrees
with FFT by >5e−10 times the larger component magnitude; return
directReference flag, correction count and maximum absolute
FFT/direct difference divided by input scale product
(referenceResidual, null for unverified large convolutions).
This preserves e.g. the signed cancellation residual 1 in the
central sample of [1e100,1,−1e100] * [1,1,1].
The reference rounds individual products; not an exact dot product
or rigorous component error bound. For larger cases genuine FFT
only, absolute/norm-scale tolerance; do not infer relative precision
of tiny coefficients. Backend identifies transform path even if
some small-work components are corrected. No silent change of
linear to circular wrapping convention.

## Actual Rust SIMD path

Rust routes each power-of-two transform to #136's verified
radix2_fft_with_backend. Scalar is explicit, Auto uses AVX when
runtime supported, otherwise ordinary scalar; explicit Simd with
unsupported hardware rejects and direct nonpower has no SIMD
path. Size1/2 reports scalar because no full vector batch.
Other ports use normal radix2/direct path, no claimed SIMD.

Executed complete single-threaded 8192-sample STFT+ISTFT benchmark
on virtualized x86_64 Intel Xeon Platinum 8573C (9 visible CPUs,
AVX detected), Rust 1.101.0, optimized explicit 2021:
L=512,H=256,F=512, periodic Hann, center true, 33 frames.
Includes plan/windows/allocation, power/density diagnostics,
actual FFT dispatch, inverse checks and weighted synthesis.
4 warmups each, 21 alternated timed runs per mode, median
microseconds. Scalar 4535.225 µs, actual AVX 3827.522 µs, 1.185×
observed ratio; max scalar/AVX spectrum component difference 0,
max AVX inverse absolute error 6.661338e−16. Run
rustc --edition=2021 -O -Awarnings tools/stft_benchmark.rs
-o /tmp/mathkit-stft-bench && /tmp/mathkit-stft-bench.
One virtualized run, not guaranteed speedup or universal parity;
no GPU or browser SIMD claim.

## Proof and reference evidence

Lean finite sample-index frame lookup, coverage and numerator
actual indexed sums, reconstruction when an exact inverse frame
is supplied and coverage nonzero, uncovered failure, nonnegative
coverage and positivity under a nonzero weight. Direct linear and
modular index convolution correspondence to pair accumulation;
character evaluation and root-of-unity multiplicative identity,
normalized convolution factor N. Exact orthogonal phase-column
hypotheses yield two-sided normalized Parseval and PSD integration,
plus odd/even Hermitian folding without doubling endpoints.
Existing main Fourier proof establishes exact inverse under root
hypotheses and #136 proves radix-stage/count identities; no claim
of proving transcendental phase generation or floating arithmetic.
Exact examples for linear/circular convolution and overlap/failure.
Direct frame workload ≤262144×256 products, FFT candidate
butterflies ≤1,572,864 for <=12 stages and frame-cell cap;
conditional numerical coverage threshold implies positive weight.
Proofs state hypotheses, no universal NOLA/FP stability theorem.

Independent [oracle](../symbolic/time_frequency.py) uses NumPy FFT,
120-digit mpmath direct DFT, independent weighted Parseval,
frame-index/time schedule, exact Fraction direct convolution and
SymPy finite cardinal/ polynomial convolution identities.
Known DC/Nyquist, odd/even, phase, alias, chirp, seeded noise,
zero-padding same-frequency alignment, exact uncovered cases,
tiny PSD and signed cancellation reference. 111 portable fixtures;
default oracle read-only; explicit --write for regeneration.
WL source validates numeric fixture tokens and ReportSucceeded
fail-exit, but Wolfram runtime unavailable.

### Executed validation

Exact implementation checkpoint 36a123d8b0ce1cc5eb072f71c814e46d6074115a:
full stacked Node 74, Python 37, Rust 41 executed tests per default
and explicit 2021 editions (33 distinct; 8 inherited Fourier/radix2
module tests repeat under imported standalone module), Julia 1,085
assertions. Final explicit frame-time and frequency-unit tests added
three Julia assertions and reran both language suites and Rust in
both editions plus Julia: 1,088 total equivalent (462 new fixtures +
40 guards, inherited 586 unchanged). All 10 stacked Lean files
compiled, 41 new theorem axiom reports standard only (propext,
Classical.choice, Quot.sound), no sorryAx.

Independent reference: 62 STFT configurations, 47 inverse roundtrips,
15 expected coverage refusals, 121 high-precision frame references,
52 direct-convolution comparisons, 111 shared fixtures. Maximum
observed scaled spectrum component discrepancy 1.134e−16,
power/density discrepancy 8.741e−16, inverse discrepancy 4.543e−16,
convolution discrepancy 4.524e−15; not general numerical bounds.
Inherited radix2 FFT 84 high-precision fixtures and independent
large direct/NumPy parity unchanged. Actual complete AVX STFT benchmark
above, no GPU claim. Wolfram delimiter and ReportSucceeded source
checks only, runtime unavailable.
