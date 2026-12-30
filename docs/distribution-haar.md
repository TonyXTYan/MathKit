# Distribution pairing and finite Haar reference

Partial backend #45/#46; no dependency on existing Fourier, #102 spectral/lock-in, #113 finite measure or #107 Legendre projection. No production UI, Pages or lab activation.

## Exact polynomial distribution pairing

Ascending integer polynomial coefficients, degree 0…6, coefficient magnitude≤1000. Center a/d with denominator d=1…1024 and |a|≤4d; positive box radius h=b/d with 1≤b≤d. Derivative order 0…6, including zero result above degree. Outputs reduced signed numerator/positive denominator pairs; JS BigInt, Rust i128, Julia BigInt, Python integers, Wolfram exact source. Reject invalid integer/shape/domain. Julia validates bounds before converting denominators, derivative orders and other scalar integers to Int; signed, unsigned, narrow and BigInt inputs have equal bounded semantics on the tested 64-bit runtime. Rational pairs need explicit conversion when displaying or JSON export (JS BigInt is not JSON serializable).

- polynomialDeltaPair(p,a,d,k) evaluates (-1)^k p^(k)(a/d), the δ derivative distribution pairing. A polynomial is a local germ; it need not be a global compactly supported test function. Choose a smooth cutoff equal to one over a neighborhood containing the support of the distribution to make the example a legitimate test pairing.
- polynomialBoxPair(p,a,b,d,k) evaluates the derivative distribution of a **uniform box** approximate identity, not a smooth Gaussian mollifier: (-1)^k (1/(2h))∫[a/d−h,a/d+h] p^(k)(x) dx. Uses exact finite even moments 1/(j+1) times h^j (odd moments zero). Returns pair, delta, absolute error, and bound h²/6 Σ |q_j| j(j−1)5^(j−2), q=p^(k) (j≥2). An exact checked inequality bounds error quadratically for |center|≤4 and h≤1; it is a finite polynomial rate, not a general distribution or function-space convergence theorem. Runtime minimum radius 1/1024; theoretical polynomial identity holds for rational h arbitrarily small. No sampled pointwise convergence claims.
- polynomialWeakJump(p,lo,a,hi,d,left,right), same shared denominator, strict lo<a<hi with bounds, step heights integer magnitude≤1000. Returns exact negativeIntegral=-∫f p', interior jump=(right-left)p(a/d), and boundary=left*p(lo/d)−right*p(hi/d). The negativeIntegral equals jump+boundary. If test polynomial vanishes at endpoints, boundary term vanishes; zero-extended step outside interval would include endpoint distributions. No silently dropping boundary terms.

Common exact denominator D=420 d⁶ (all even moment denominators 1,3,5,7 divide 420). Integer derivative coefficients and binomial terms produce exact numerator; final rational pairs reduce by gcd. Exact bound on absolute derivative-polynomial sum for degrees/order ≤6 and |x|≤5 is at most 22,461,000 across all orders with coefficients magnitude≤1000 (sum of absolute coefficients times 5^degree). Thus each signed weighted numerator and intermediate absolute term sum is bounded by this value×D; difference by twice that. Error cross-product 2×22,461,000×D×6d² < 2^117 for d≤1024; bound cross-product likewise smaller than 2^117 (second derivative coefficient absolute sum ≤22,461,000, b²≤1024²). Weak jump terms include step magnitude≤1000 and remain far below 2^127. Rust i128 arithmetic chosen for these exact ranges; no binary64 cancellation.

## Finite Haar conventions

Input lengths n power of two 1…1024, integer samples |x|≤10⁶; no implicit padding. Sum/difference (not √2 normalized) Haar: each pair maps (a,b)→(a+b,a−b), recursively analyze sums. Flat output root full sum then details coarse-to-fine, left-to-right per level. At level block k=1,2,4,…,n/2, support m=n/k, detail is difference of left/right sums. Orthonormal coefficient is detail/√m and root/√n. Coefficients bounded by support×10⁶, validated for externally supplied arrays.

- finiteHaarAnalyze(values) returns coefficients.
- finiteHaarSynthesize(coefficients) returns exact integer valuesScaled=n*x and scale=n. Coefficients need not come from integer-valued input; synthesis can yield fractional samples, especially after thresholding. At each level current scaled parent ±k*detail gives next scaled sums; no rounding/division in recurrence. Divide final values by n for display.
- finiteHaarEnergy returns exact integer n×Σx_i² = root²+Σ k detail². Uses BigInt/i128 rather than JS Number when energy exceeds 2⁵³. Arbitrary valid coefficient input may reconstruct values exceeding initial sample bound; this is allowed in synthesis but not re-analysis without explicit rescaling.
- finiteHaarThreshold(coefficients,t) accepts integer threshold t=0…32,000,000 in orthonormal coefficient magnitude units, leaves DC/root untouched, discards detail when detail²<t²*m (ties retained), returns modified coefficients, count of nonzero removed details and removedEnergy scaled by n. Exact reconstruction squared error Σ(x_i−x'_i)²=removedEnergy/n. For scaled output, Σ(valuesScaled−filteredScaled)²=n×removedEnergy. No soft threshold or noise-model claim.

Analysis and scaled synthesis use O(n) additions/subtractions, O(n) allocated result storage. At n=1024 each scaled sample magnitude≤11×n×10⁶<2⁵³; every integer addition exact in JS. Weighted energy for even all-per-support-max coefficients ≤11×n²×10¹²; i128/BigInt exact. No FP/FFT dependency or floating spectrum convention conflict. 

## Evidence

symbolic/distribution_haar.py independently uses SymPy derivative/integrals, direct rational Haar block basis analysis/synthesis, normalized Haar matrix exact orthogonality (n=1,2,4,8,16), weighted Parseval, threshold error and 468 exact fixtures. Includes extreme d=1024, center=4, h=1 and all coefficient magnitudes 1000 for all orders, endpoint/cutoff boundary cases and n=1024 maximum coefficients (energy exceeds signed i64). Cross-language TSV serializes exact integers as text.

lean/DistributionHaar.lean exact rational algorithms: polynomial derivative iteration and sign, even box moment Pascal formula and antiderivative equivalence over supported degrees, explicit h² factor and full exact quadratic error bound for degree≤6 under |x|≤4, |h|≤1 (also any supported derivative order), exact rate checker, weak jump boundary identity; actual pair transform/reconstruction and depth, multilevel weighted Parseval, scaled inverse correspondence, arbitrary well-shaped synthesis energy, threshold energy split and exact reconstruction-error identity. 63 named theorems compiled and axiom-audited without sorryAx. Lean is exact mathematical reference, not a proof of JS/Rust arithmetic operation implementation/bounds, general weak convergence, or continuous wavelet theory.

Commands from repo root:

    npm test
    python3 -m unittest discover -s tests -p 'test_*.py'
    python3 symbolic/distribution_haar.py
    for f in rust/*.rs; do rustc --test "$f" -o /tmp/mathkit-rust-test && /tmp/mathkit-rust-test || exit; done
    for f in tests/*.jl; do julia --startup-file=no "$f" || exit; done
    for f in lean/*.lean; do lean "$f" || exit; done
    (cat lean/DistributionHaar.lean; grep '^theorem ' lean/DistributionHaar.lean | sed -E 's/^theorem ([^ ]+).*/#print axioms MathKit.DistributionHaar.\1/') | lean --stdin
    wolframscript -file tests/distribution_haar.wl

Executed Node 72 tests, Python 35, Rust 30, Julia 1,139 assertions (including 297 additional signed/unsigned/narrow/BigInt representation and rejection checks), all nine Lean files compiled, 63 axiom checks, 468 independent exact fixtures and five symbolic basis checks. Node 24.24.0, Python 3.12.16, Rust 1.101.0, Julia 1.11.7, Lean 4.36.0, SymPy 1.14. Wolfram source and TSV test supplied but NOT executed (no runtime); delimiter check only.

CPU smoke Node 24.24, 20 warmup calls, median five batches of 100 calls: n=1024 Haar analysis 0.0459ms, synthesis 0.0167ms, threshold 0.0803ms; bounded degree-six box pair 0.0117ms. No accelerator hardware or actual GPU/SIMD benchmark available. Exact bounded scalar arithmetic and small measured transform workload make GPU launch/transfer unjustified for reference implementation; batched large wavelet grids may merit separately benchmarked SIMD/GPU with exact parity and fallback.

Remaining #45/#46: genuine general test function spaces/smooth mollifiers, Fourier transforms of distributions, weak/Sobolev formulations, continuous and STFT/time-frequency uncertainty, convolution extensions, other wavelets, denoising models and boundary treatment, UI and accessibility. No issue closure, merge, promotion or production activation.
