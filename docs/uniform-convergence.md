# Uniform distribution, finite sample means and LLN/CLT diagnostics

Partial #39 backend, explicit stack on #151 (which itself requires #100). Merge parent first. Actual parent `openUniform` / `open_uniform` and standard normal law reused; no duplicate RNG or normal approximation algorithm.

## Affine uniform law

`affineUniformLaw(a,b,x,p)`: finite binary64 coordinates within ±10⁹⁰, nonzero magnitude at least10⁻⁹⁰, width b−a at least10⁻⁹⁰. Probability 0≤p≤1, nonzero p≥10⁻⁹⁰. Rust typed f64; Python accepts bounded int/float, Julia/Wolfram validate bounds before binary64 conversion and reject nonzero conversion lost to zero. Semantics are stored numbers. PDF=1/(b−a) on [a,b), zero elsewhere (endpoint density convention, no mass atoms). CDF and survival use smaller tail directly, so a rounded 0/1 does not erase the separately returned other tail. `cdfEndpointRounded` / `survivalEndpointRounded` indicate rounding to an endpoint at an interior x. Mean midpoint; variance width²/12. Quantile uses error-free product/compensated expansion of (1−p)a+pb, including the low residual of 1−p, avoiding severe signed cancellation. Wolfram source uses exact stored binary-rational arithmetic before machine conversion. Endpoints exact p=0/1; an interior p can round to a or b for close endpoints, `quantileInteriorResolved=false`, no fake distinct realization. Quantile and other FP references tested, not claimed universally correctly rounded.

## Exact finite IID mean law

`uniformMeanLaw(n,m,d)`: 1≤n≤10, 1≤d≤64, 0≤m≤d, x=m/d. For ideal IID U(0,1), distribution of mean = scaled Irwin–Hall law. Let s=n m/d. Inclusion-exclusion on the unit hypercube gives CDF

`Σ_{k=0}^n (−1)^k C(n,k) max(nm−kd,0)^n / (n! d^n)`,

with zero terms skipped. Survival is exact complement *before* floating conversion; derivative density of the mean is n times the analogous power n−1 / ((n−1)! d^(n−1)). At x=0 or1 return the exact CDF endpoints, n=1 density on [0,1), n>1 density zero at endpoints. Rational fields reduced, serialized as decimal numerator/denominator strings (Rust exact i128 pairs); numeric fields rounded. No signed floating cancellation in the finite law. Internal two-sided tail denominator ≤128, so absolute sum controlled by 2^10 (10·128)^10 <2^127, density numerator controlled by 10·2^10(10·128)^9 <2^127. Fixed factorial/denominator and pair counts fit Rust/Julia bounded integers. All branches enforce caps before computation.

Ideal mean=1/2, variance 1/(12n) follows from additivity of independent/pairwise uncorrelated variances. The normal comparison uses exact parent standard normal at z=(2m−d)/d·√(3n). It is **an approximation**, not exact finite law nor a generic CLT proof. Standardized values outside the parent's tested |z|≤38 domain have null normal CDF/survival. No clipping to fabricated precision.

`uniformMeanTail(n,m,d,mode)`: positive tolerance ε=m/d, n≤4096. `fresh` hypothetical IID model variance 1/(12n); `copied` hypothetical perfectly dependent copies of one U variance 1/12. Chebyshev upper bound min(1, variance/ε²) exact rationals. Continuous exact finite two-sided probability P(|mean−1/2|≥ε) is zero when ε≥1/2; otherwise symmetry gives twice the CDF at 1/2−ε when effective sample size≤10 (copied effective size=1); null when outside finite law support. Never claim this bound guarantees convergence for arbitrary dependent samples. LLN convergence in probability for ideal IID finite variance follows as n grows from this bound, not from any deterministic seed trace.

## Deterministic midpoint-grid experiment

`seededUniformTrace(seed,n)`: n≤4096, actual #151 open uniform draw. Each exact grid coordinate (2s+1)/2³³ where s is new 32-bit seed. Return exact numerator, cumulative prefix numerator, numeric prefix mean and final continuation seed. Every prefix numerator ≤4096·2³³ <2^46. Replay by concatenating actual draws and add prior prefix offset for cumulative sums. This finite-grid generator is deterministic, **not exact continuous IID**.

`uniformMeanExperiment(seed,n,repetitions,m,d,mode)`: 1≤n≤512, 1≤repetitions≤4096, n·repetitions≤16384. Fresh mode uses n actual draws per trial; copied mode one draw then repeats it n times. Exact mean numerator/denominator and exact rational threshold count s·d≤m·n·2³³, each product <2^49. Return numeric empirical CDF, final seed, actual draws and finite ideal CDF if available. `mcSE` plug-in Bernoulli standard error **only** interpretable with independent ideal repetitions; zero at empirical 0/1 is not proof of certainty, and PRNG correlations are not guaranteed absent. `standardized` uses **IID-model scale √(12n)** for both modes to make dependent-copy failure visible; it is not copied-mode own variance normalization (actual ideal copied variance stays 1/12). Normal comparison null in copied mode. A finite closeness plot is not proof of generic CLT or independence.

## Validation and proof limits

Independent SymPy piecewise convolution constructs densities by fₙ₊₁(x)=CDFₙ(x)−CDFₙ(x−1), and integrates each polynomial exactly, independent of inclusion-exclusion implementation. Stored Fraction verifies affine quantities, independent integer LCG recurrence verifies every returned sample/seed. Lean actual bounded numerator/denominator/companion functions, finite exact computational checks, complement/range conditional certificate, affine inverse, variance scaling under hypotheses, prefix sum bound/concatenation and rational Chebyshev atom/sum. Analytic Irwin–Hall volume derivation, real CDF calculus and normal CLT theorem are documented mathematical references, **not** fully formalized general measure/probability convergence theorems. No claimed proof of random independence or floating-point arithmetic. GPU/SIMD not used: small exact bounded integer scalar kernels, sequential RNG and no benchmark claim.

Reproduce:
- node --test tests/probability/uniform-convergence.test.mjs
- python -m unittest discover -s tests -p test_uniform_convergence.py
- rustc --edition=2015 --test rust/uniform_convergence.rs -o /tmp/uniform && /tmp/uniform (also edition2021)
- julia --startup-file=no tests/uniform_convergence.jl
- python symbolic/uniform_convergence.py (read-only by default, explicit --write regenerates)
- lean lean/UniformConvergence.lean
- wolframscript -file tests/uniform_convergence.wl (source only, runtime unavailable/unrun, ReportSucceeded runner)

No UI, production Pages, merge, promotion or issue closure.
