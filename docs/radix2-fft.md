# Radix-2 FFT and native SIMD

Partial backend #77: genuine power-of-two complex FFT, explicit normalized forward/inverse convention, exact cardinal twiddles, and a real native Rust AVX butterfly path with scalar fallback and measured parity. Not a complete parallel-computing workbench, arbitrary-length FFT, GPU kernel, or float-error formalization. Existing direct [Fourier API](../js/analysis/fourier.js) remains unchanged; the new algorithm is validated against that direct reference and independent DFT/FFT oracles, not a duplicate direct DFT.

## Algorithm and API

`radix2Fft(samples,inverse=false)` takes a nonempty power-of-two length N≤65,536, each complex sample an ordered [real,imaginary] binary64 pair. Forward component magnitude ≤1e100, inverse ≤2e100, finite real values only. The inverse cap is twice the forward cap to admit normalized coefficients even when rotating complex components raises a component above the forward cap; inverse output can exceed the forward input cap. These intentionally conservative ranges keep intermediate sums below 4e100×N (<3e105) and products safely finite; they are not a promise of componentwise relative accuracy at tiny cancellation residuals or subnormal underflow. Input is copied and not mutated.

Forward output c_k=(1/N)Σ_j z_j exp(−2πijk/N), inverse z_j=Σ_k c_k exp(+2πijk/N). Storage bins k=0..N−1 match the main DFT ordering (when labeled as signed frequencies, positive Nyquist is N/2 and bins>N/2 correspond to k−N). N=1 is identity. The implementation uses iterative in-place radix-2 decimation-in-time: bit-reversal permutation, then stage lengths m=2,4,…,N, each with N/2 butterflies. For each pair a,b and twiddle w, output a+w b and a−w b. Precompute twiddles once per stage, with nearest-quarter reduction (exact dyadic rational turns), then rotate sine/cosine back; integer cardinal twiddles have exact zero/one components. This is not the generic arbitrary-frequency phase engine from #102; no unmerged dependency. Explicit FFT normalization occurs only after the final forward stage. The inverse changes the twiddle sign.

Exact operation count N log₂N/2 butterflies, O(N log N) work plus O(N) input/permutation/output storage and up to N/2 stage twiddles. NumPy/direct DFT parity is a norm-scaled tolerance, not per-component relative precision. Subnormal input is admitted, but products/normalization may underflow; the included constant smallest-subnormal example is specifically verified. Floating roundoff depends on data; no floating associative regrouping or guaranteed bit-for-bit results across runtimes.

## Real CPU SIMD path

Rust `radix2_fft(samples,inverse)` is scalar; `radix2_fft_with_backend(samples,inverse,Backend::{Scalar,Auto,Simd})` returns values and actual backend label. Auto checks x86/x86_64 AVX availability (including OS runtime support) and otherwise runs plain scalar; explicit Simd errors if unsupported. N=1 or 2 honestly reports scalar because there is no full two-complex vector batch. For m≥4, AVX packs two adjacent [re,im] pairs in four f64 lanes, uses an in-pair permutation, signed imaginary multiplier, separate packed multiply/add and packed add/sub outputs. Inputs are copied, adjacent loads/stores are unaligned and bounded to disjoint stage halves, with no fused multiply-add in the intrinsic path. Scalar and AVX use the same twiddles. On other targets scalar remains available; SIMD is not asserted for JS/Python/Julia/Wolfram and no WASM/GPU kernel is claimed. GPU device was not available in this cloud executor.

### Measured complete-transform benchmark

Actual rerun after recovering the cloud workspace, AMD EPYC 9V74 80-Core Processor underlying host (9 visible logical CPUs), x86_64 AVX feature detected, Rust 1.101.0, `rustc --edition=2021 -O tools/fft_benchmark.rs -o /tmp/mathkit-fft-bench && /tmp/mathkit-fft-bench`. Single-threaded complete transforms including allocation, bit reversal, twiddle generation and normalization. Deterministic input, 4 warmups per mode, 21 timed runs each alternating order, median wall time in microseconds. No CPU pinning; virtualized host contention/timing will vary.

| N | Scalar median µs | AVX median µs | Observed scalar/AVX | Max scalar–AVX absolute error | Max AVX roundtrip absolute error |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 26.910 | 21.462 | 1.254× | 0 | 2.498e−16 |
| 16,384 | 635.402 | 473.832 | 1.341× | 0 | 4.441e−16 |
| 65,536 | 3,851.196 | 2,938.574 | 1.311× | 0 | 4.996e−16 |

Original main direct DFT at N=1,024: single observed 57,814.350 µs, max FFT–DFT component error 4.857e−17. This is a single sanity comparison, not a median throughput claim. Measurements support a genuine AVX speed advantage on this run and exact observed scalar parity on the benchmark data; they do not promise a universal speedup or exact parity on all architectures. Independent pre-reset run was also executed but the source/worktree was rolled back; the table above is the rerun on reconstructed, checkpointed source, not reusing lost-timing estimates.

## Validation and proof boundary

Actual JS/Python/Rust (default and explicit 2021)/Julia execute 84 shared 100-digit direct DFT fixtures across N=1..64, normalized/inverse directions, impulse, constant, alternating and random scales 1, 1e−100, 1e99; main direct DFT cross-checks and real max-length roundtrips. Rust Auto and native AVX compared with scalar; no fake SIMD fallback label. The independent Python oracle compared high-precision direct DFT, existing main DFT and actual NumPy 2.3.5. Observed worst scaled errors on small cases: high precision 7.175e−17, NumPy 6.731e−17, main DFT 1.911e−16. Independent normalized NumPy parity across N=1024/8192/65536 max absolute error 1.215e−17, inverse roundtrip 5.552e−16. Wolfram source and an inert numeric-fixture parser plus ReportSucceeded fail-exit runner are supplied, but Wolfram runtime unavailable/unrun.

Lean formalizes exact complex polynomial identities, sum even/odd partition, radix-2 stage decomposition under explicit root/twiddle relationships, both output butterflies, conjugate inverse scaling and actual packed AVX lane algebra, butterfly operation count, bounded recursive bit-reversal index and bit-word reversal involution. These are exact integer-polynomial identities and structural reference claims; no formal transcendental root-of-unity proof, iterative buffer permutation equivalence, compiler/AVX semantics or floating error bound. Runtime and independent oracle tests address executable parity.
