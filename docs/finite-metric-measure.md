# Finite metric and atomic measure reference

Partial backend #42/#44. Independent of controlled-English finite logic #106 and exact function/sequence convergence and polynomial projection #107. Finite integer-distance models, not general real metric-space/completion or Lebesgue theory proofs.

## Metric contracts

All indices are zero based, n=1…64, row-major n² integer distances 0…1,000,000. Malformed arrays, unsafe/noninteger, negative distances or out-of-range inputs raise error. MetricCheck returns [0,-1,-1,-1] when valid, otherwise first witness in deterministic order: [1,i,i,-1] nonzero diagonal; [2,i,j,-1] off-diagonal zero in either direction; [3,i,j,-1] asymmetry; [4,i,j,k] triangle d(i,k)>d(i,j)+d(j,k). Subsequent metric operations require a validated metric, with validation recomputed, O(n³). Julia validates every bounded scalar before converting to Int, so UInt/UInt8/Int8/Int16/BigInt representations cannot wrap index products or alter signed witness sentinels.

- finiteMetricBall(n,dist,center,num,den,closed) returns sorted indices with den*d(center,i)<num (open) or ≤num (closed). num=0…10⁶, den=1…10⁶, zero open radius is empty, zero closed radius is the center.
- finiteMetricContraction(n,dist,map,start,num,den) checks all pairs for den*d(f(i),f(j))≤num*d(i,j), strict ratio num/den<1. Out-of-range map indices/invalid ratio rejected. Returns valid=false and first counterexample pair, or valid=true, fixed, actual orbit including both endpoints once and exact distances to fixed. False means given ratio failed, not proof no contraction ratio exists. Exact integer distances strictly decrease between successive points unless fixed, so fuel d(start,f(start))+1 suffices; finite map has a unique fixed point and no nontrivial cycles under hypotheses. Lean proves termination within that fuel, uniqueness, geometric error q^k d(f^k(x),fixed)≤p^k d(x,fixed), and posterior bound (q−p)d(x,fixed)≤q d(x,f(x)). The runtime does not exponentiate ratios (no overflow); returns exact actual observed distances instead. Full completeness theorem for arbitrary metrics not supplied.
- finiteMetricCauchyTail(n,dist,sequence,num,den): sequence length 1…128, positive epsilon num/den. Returns exact suffix diameters and earliest suffix strictly below epsilon. Last singleton has diameter 0, so witness always exists on a finite observed sequence. O(m²) incremental suffix pairs; this is only a finite observation certificate, not a Cauchy property of unobserved continuation.

## Atomic measure contracts

All atoms explicit; integer nonnegative weights (not necessarily normalized) and integer values, 1…64 atoms, |value|≤10⁶, weight≤10⁶. Subset is a distinct zero-based index list, may be empty. Repeated indices rejected to preserve subset semantics. All sums use exact integer arithmetic in JS safe range (maximum signed or L1 integral magnitude 6.4×10¹³; deviation sum ≤1.28×10¹⁴; metric products ≤10¹²; product integral below).

- finiteAtomicMeasure(w,subset): total weight of selected atoms.
- finiteAtomicIntegral(w,values,subset): mass, signed integral, L1, sorted distinct levels each with exact mass and sorted atom indices; retains zero-mass levels. Level sum equals pointwise weighted sum. No sampling, no quadrature or Riemann-to-Lebesgue equivalence assertion.
- finiteAtomicDeviation(w,reference,sample,num,den): positive epsilon; bad event |sample−reference|≥epsilon (strict threshold complement); returns badMass, weighted L1 deviation, essentialMax over positive-weight atoms (0 for all-null measure), pointwiseMax over all atoms including null, and bad subset. Thus pointwise vs almost-everywhere distinction is explicit. Exact Markov inequality num*badMass≤den*L1 proved in Lean over unbounded Nat; ports avoid constructing potentially larger diagnostic products in binary64; external oracle uses exact Python integers.
- finiteObservedTailBelow(values,threshold): 1…128 nonnegative integer observations ≤10¹⁵; positive integer threshold≤10¹⁵+1. Earliest suffix with all observations strictly below threshold; length sentinel when none nonempty. Can use on successive pointwise/essential maxima, L1, or bad mass, but does not certify infinite limiting claims.
- finiteAtomicProductIntegral(rowWeights,colWeights,values): each axis 1…32, weights≤1000, signed values |v|≤10⁶, row-major. Exact direct and both iterated totals and unweighted-by-outer-measure inner sums. Max absolute sum 32²×1000²×10⁶=1.024×10¹⁵ <2⁵³, including all intermediate absolute sums. Finite Fubini exact, not general Tonelli/Fubini/Radon–Nikodym proof.

## Executed verification

symbolic/finite_metric_measure.py uses independent SymPy matrices and exact Fraction arithmetic, exhaustive finite pair/triple axioms, independent map graph and exact geometric/posterior checker, explicit subsets/level groups and matrix bilinear forms. 375 independently checked cross-language fixtures include valid line and ultrametric chains, maximal n=64 metric size, invalid diagonal/zero/asymmetry/triangle, strict radius boundaries, true/false contraction ratio, long finite convergent chain, null atoms, empty subsets and exact max-magnitude product/sum cases. Shared fixtures are integer TSV (zero-based indices). Public names are unique against earlier draft exports.

lean/FiniteMetricMeasure.lean implements exact Fin-indexed metric axiom and contraction checkers with soundness/completeness, actual bounded walk transition/head/last/length, fuel correctness and unique fixed point, geometric/posterior bounds, open/closed ball characterization, exact diameter and incremental suffix recurrence, earliest-tail witness and minimality, atomic measure/integral additivity/linearity/monotonicity, distinct-level integration grouping, finite Markov/L1 bounds and finite Fubini (both orders). Exact formal integer model, not machine runtime proof or claims about arbitrary continuous/infinite spaces. Forty-six named theorems compiled and axiom-audited (no sorryAx); all nine repo Lean files compiled.

Run from repository root:

    npm test
    python3 -m unittest discover -s tests -p 'test_*.py'
    python3 symbolic/finite_metric_measure.py
    for f in rust/*.rs; do rustc --test "$f" -o /tmp/mathkit-rust-test && /tmp/mathkit-rust-test || exit; done
    for f in tests/*.jl; do julia --startup-file=no "$f" || exit; done
    for f in lean/*.lean; do lean "$f" || exit; done
    (cat lean/FiniteMetricMeasure.lean; grep '^theorem ' lean/FiniteMetricMeasure.lean | sed -E 's/^theorem ([^ ]+).*/#print axioms MathKit.FiniteMetricMeasure.\1/') | lean --stdin
    wolframscript -file tests/finite_metric_measure.wl

Executed Node 72 tests, Python 35, Rust 30, Julia 867 assertions (118 new bounded integer representation checks); Node 24.24.0, Python 3.12.16, Rust 1.101.0, Julia 1.11.7, Lean 4.36.0, SymPy 1.14. Wolfram source and TSV validation supplied, NOT executed (runtime unavailable). Delimiter check is not runtime validation.

CPU smoke (Node 24.24, 5 warmup calls, 5 batches of 50 calls, median elapsed per call): n=64 line metric 0.7176 ms, validated constant contraction 0.7027 ms, 32×32 product integral 0.0612 ms. No GPU/SIMD claim; tiny bounded exact discrete domains and cubic checker have modest measured CPU cost. Batched large metric validation could be accelerated separately with real executed exact/parity and benchmarks; no accelerator available here.

Remaining #42/#44: infinite/function-space metrics/completions and Cauchy proofs, general Banach fixed-point theorem, measure sigma-algebra generation/completion, continuous/dyadic approximations and Riemann/Lebesgue comparison, convergence theorem formalizations beyond finite sums and observed tails, continuous Fubini/Tonelli and Radon–Nikodym examples, visual/UI prototypes and accessibility. No issue closure, UI or GitHub Pages activation.
