# Euclidean parallel-beam disk and filtered backprojection

Partial backend #94. **Explicit stack on #136** (radix2 FFT exact head cddf4953e9f9a70f68df28215dc168a7e42747ff); that parent must integrate first. JS/Python/Rust/Julia/Wolfram call the actual parent transform, not duplicate FFT code. Distinct from #141's finite modular torus inverse. This is a synthetic mathematical reference, not clinical interpretation, an arbitrary-geometry tomographic solver, a general regularized inverse or a proof of reconstruction convergence.

## Domain, geometry and conventions

Detector count D=power of two from 8..256, angle count M=2..128. Detector half-range H in [1e-3,1e3], spacing Δ=2H/D and center sample t_j=(j−(D−1)/2)Δ, j=0,…,D−1. Midpoint angles θ_i=(i+1/2)A/M over angular span A∈[π/16,π]. Full span π covers parallel-beam directions exactly once; shorter spans are limited-angle data, not full inverse. At a full-span exact cardinal midpoint π/2, sine=1 and cosine=0. No maximum-resolution or exact angular bandlimit claim.

Each synthetic disk [cx,cy,r,a] is a uniform signed scalar density, radius r in [H/1024,H], center within H and hypot(cx,cy)+r≤0.8H. Up to16 disks including the empty zero phantom; amplitude exact zero or |a|∈[1e-50,1e50]. Actual projection is 2a sqrt((r−|t−c·n|)(r+|t−c·n|)) when inside disk; zero otherwise. The factored chord avoids subtracting nearly equal squared radii; compensated sum for projected center and signed disk contributions. nearTangentCount records tests within 64εH of the computed tangent, where binary64 classification/chord can be sensitive; it is not a certified geometric enclosure. The supplied sinogram accepts real finite entries zero or |value|∈[1e-100,1e60]. Nonzero output below this range is refused, not silently rounded. No arbitrary dynamic-range cancellation promise.

## FFT filtering and backprojection

Using cycles per unit Fourier convention P(θ,ν)=∫p(θ,t)exp(-2πiνt)dt, continuous ideal inverse is f(x)=∫_0^π ∫ |ν| P(θ,ν) exp(2πiν x·n) dν dθ, under assumptions for ideal complete projection data. For the finite reference, pad the D detector samples with zeros on the right to length P=D×padding, factor 2 or 4. This extends finite data, not detector resolution or additional measured angles. Parent FFT forward is 1/P, inverse unscaled. Multiply each frequency bin by |k_signed|/(PΔ), where |k_signed|=min(k,P−k), DC zero, Nyquist counted once. Optional Hann taper 0.5(1+cos(2π |k_signed|/P)), Nyquist exactly zero. Inverse FFT then crop first D real samples. Sine/cosine frequency interpretation, zero padding and crop are explicit. Parent normalized DFT convention gives the correct discrete inverse ramp with Δ frequency units; **no extra factor P or 2π**. This approximates the ideal filter using a finite periodic padded convolution; padding is not exact infinite zero extension.

Image grid N=8..128 pixels per side, physical half extent E in [H/1024,H]; centers x_j=(j−(N−1)/2)(2E/N), y rows increase upward in mathematical coordinates. Entire pixel center square must satisfy E(1−1/N)√2≤max detector center ×(1−64ε), so there is no silent out-of-range interpolation/zero extrapolation. At each pixel project to t=x cosθ+y sinθ, detector index u=t/Δ+(D−1)/2, linear interpolation between neighboring filtered center samples. Sum all angular samples with compensated addition and multiply by A/M (π/M for full span). Limited angle identifies partial backprojection only; no renormalization by π/A. Filter and padding can be varied independently; taper suppresses high-frequency components but is not an arbitrary inverse regularizer.

Output reports detector/angle grids, actual filtered projections and reconstructed image, FFT length, max imaginary residue, filter type, angular span/full flag, and practical roundoff indicator. Imaginary residue exceeding indicator rejects (real-data symmetric filter expected real). Reconstruction indicator combines scale-based FFT and interpolation/accumulation heuristics; relativeResolved requires |pixel|>1024×indicator. These are **not rigorous floating-point error bounds**, and no certification of physical/discretization accuracy. Near cancellations may be flagged unresolved; exact zero may also be unresolved. The reference does not promise relative component parity for arbitrary extremes.

## APIs and actual validation

JS diskParallelSinogram/rampFilteredProjection/parallelFilteredBackprojection, Python/Rust/Julia snake_case, Wolfram DiskParallelSinogram/RampFilteredProjection/ParallelFilteredBackprojection. Rust additionally provides with_backend variants using the parent runtime AVX/Auto/Scalar selector for each forward/inverse FFT; explicit SIMD unavailable fails (parent behavior), actual backend label and FFT call count returned. Backprojection interpolation itself is scalar; no fake SIMD claim. Wolfram source and ReportSucceeded process fail-exit runner supplied, runtime unavailable/unrun.

Independent NumPy analytic disk vectorization/FFT/filter/linear interpolated FBP and 100-digit direct finite DFT subset, exact SymPy chord/interpolation identities. Fixture default read-only verify, --write regenerate. 57 fixture rows (18 disk,24 filter,15 FBP), 10 direct high precision filters; all inherited #136 fixture source unchanged. Tests include exact tangent, signed cancellation, zero, Hann DC/Nyquist, bounded shape and FOV refusal. Lean actual finite weighted complex-bin/multiplier reference and linearity, parent exact radix decomposition separate, normalized scale commutation, signed-bin symmetry/DC/Nyquist, interpolation endpoints/linearity/convex bounds, finite angular addition and normalization, chord squared identity/reversal/nonnegativity. No universal Fourier inversion, infinite convergence, transcendental or FP error theorem.

An independent numerical disk example (radius .4, amplitude1, H=1, N=48, E=.6, padding4, ramp, full span): interior r<.3 mean across (D,M)=(32,32),(64,64),(128,128),(256,128) is 1.00741435, .99264093, .99555220, .99596450; exterior r>.5 RMSE .01106478, .00504514, .00432685, .01556192. These observed sampling/software errors are not monotonic convergence: increasing detector samples without enough angles may worsen angular aliasing. No clinical claims.

## Measured actual full Rust FBP benchmark

On x86_64 AMD EPYC 9V74 host, 9 visible logical processors, Rust 1.85.1, release compile using rustc --edition=2021 -O -Awarnings tools/fbp_benchmark.rs -o /tmp/fbp-bench. Actual synthetic signed two-disk sinogram precomputed (excluded from timing), Hann filter, full span. Timed complete filter + FFT allocation + interpolation/backprojection + output, 3 warmups and 9 repeats per mode alternating order, median wall times. No CPU pinning; VM contention/runtime will vary. All observed scalar-vs-AVX output difference exactly 0, actual AVX path label and 2M FFT calls.

| D / M / image N / padding | Scalar ms | AVX ms | observed ratio |
| --- | ---: | ---: | ---: |
| 64 / 32 / 32 / 2 | 1.044538 | .995574 | 1.0492x |
| 128 / 64 / 64 / 2 | 6.693722 | 6.367379 | 1.0513x |
| 256 / 128 / 32 / 4 | 20.310243 | 17.663085 | 1.1499x |

CPU FFT SIMD applicable and actually executed; the end-to-end speedup is workload-dependent. No GPU/WebGPU device available or shader implemented/tested here. GPU projection/BP remains a separate hardware-validation opportunity.
