# Paired stochastic path and importance sampling references

Partial backend slice for #68 and #69. Uses **supplied dyadic increments and supplied importance weights**; no RNG duplication, no reliance on unmerged #100 or #117. No production UI/Pages. JavaScript exports from `@tonyxtyan/mathkit/analysis` and corresponding Python, Rust, Julia, Wolfram source.

## Exact finite path

`dyadicIncrementCertificate(increments,block)`: increments are integer ticks −8192..8192, 1–4096 entries. A physical tick denotes 1/1024; returned path and increments are in ticks, variation and integral sums in tick². Coarse block size must be a positive integer divisor of path length. Coarse increment equals sum of contiguous fine increments; both paths include start 0. Exact integer bounds: |W|≤4096×8192=33,554,432, square≤2^50; fine QV≤2^38 and coarse QV≤2^50; each left/right sum is bounded by the square of the sum of absolute fine increment ticks (≤2^50), twice-midpoint still below 2^53. JS, Python, Rust, Julia return exact integers in shared safe range; no floating-point summation.

For increments d_i and left endpoint w_i, Q=∑d_i², L=∑w_i d_i, R=∑(w_i+d_i)d_i. Exact finite identities 2L+Q=W_final², R−L=Q, L+R=W_final². Midpoint sum is (L+R)/2. Coarsening preserves terminal path and midpoint sum but does not in general monotonically change QV (two-step difference 2ab can be either sign). These are finite algebra, not proof that any supplied increment sequence is Brownian, or that Ito/Stratonovich stochastic limits exist.

## Coupled GBM reference

`pairedGbmDyadic(x0,mu,sigma,dt,increments,block)`: all parameters integer ticks, physical values divided by 1024. x0 ticks 0..1,000,000, drift −2048..2048, volatility 0..2048, time step 1..1024, 1–512 supplied increment ticks, same per-increment range as above; total physical time ≤64. Coarse dt equals fine dt × block and ΔW is exact sum of contiguous fine ticks. No Gaussian assumption enforced; for stochastic interpretation, caller must supply appropriate independent Gaussian increments (or explicitly approximate them).

Linear multiplicative GBM SDE dX=μ X dt+σ X dW. Euler factor 1+μdt+σΔW; Milstein adds σ²(ΔW²−dt)/2. Let B=1024 and integer ticks m,s,t,d. Exact common numerators:
- Euler: a=B²+m t+s d, denominator B².
- Milstein: 2 B² a+s²(d²−t B), denominator 2 B⁴.

Even on coarse blocks the widened integer numerator is bounded within signed i128 (JS BigInt, Python int, Rust i128, Julia Int128, WL exact integers). Convert once to binary64 and multiply states. This avoids rounded cancellation of factor terms and distinguishes exact zero factors. Finite schemes may produce negative state or hit zero; those are permitted numerical outcomes, not confused with the true positive GBM solution. A nonzero step whose rounded state is subnormal/zero/overflow is rejected (no silent underflow). Analytic terminal reference x0 exp[(μ−σ²/2)T+σW_T] uses a dyadic integer numerator for the log growth, then ordinary binary64 elementary functions (log-space for extreme exponents). Exact final reference must likewise be normal finite when x0≠0, else reject; zero initial state remains zero. Returned fine/coarse Euler/Milstein histories, exactFinal, time, terminalBrownian and logGrowth. Approximate numerical state products are not rigorous FP enclosures.

Work O(n), storage O(n) for returned trace; scalar dependent step recurrence not a GPU benchmark. Julia validates all scalar/array tick and block values then converts to Int before arithmetic/indexing; widened factor, variance use Int128. Rust typed i64 input/arguments. Wolfram source uses exact stored machine values for step checks and exact dyadic numerators; no runtime available.

## Importance estimation

`dyadicImportanceEstimate(payoffs,weights)`: 1–128 matching integer arrays, payoff ticks −8192..8192 (physical payoff ±8), nonnegative likelihood ratio ticks 0..8192 (physical ratio ≤8). Values represent supplied proposal draws and likelihood ratios p/q, not generated, nor guaranteed to correspond to a normalized target. Return exact reduced numerator/denominator pairs for ordinary mean of z_i=f_i w_i, self-normalized sum(z)/sum(w), weight ESS (sum(w))²/sum(w²), and mean weight. Ordinary estimate remains valid zero if all supplied weights zero; self-normalized estimate and ESS are null since denominator is zero. n=1 sample variance and standard error null. Otherwise sample variance uses exact widened centered numerator n∑(yTick*wTick)²−(∑yTick*wTick)² divided by n(n−1)B⁴, then standard error sqrt(s²/n). Bounds allow exact widened integer numerator; ordinary/self-normalized/ESS/mean-weight ratios fit safe integers. Cancellation and nearly uniform weighted products do not cause negative or falsely zero variance.

The ordinary importance mean is unbiased under correctly normalized target/proposal densities, adequate proposal support, correct proposal marginals for each draw, and a finite first moment; independence is not required for this expectation identity (linearity). The usual sample SE formula returned here assumes independent identically distributed proposal draws with finite variance; it is not a dependence-adjusted uncertainty estimate. Self-normalized ratio generally biased at finite n. Weight-only ESS is a diagnostic, not a proof of effective independent samples or MCMC mixing. Exact two-state reference: target (3/4,1/4), proposal (1/2,1/2), f=(1,4), ratios (3/2,1/2); target mean 7/4, proposal weighted one-draw variance 1/16 versus direct target variance 27/16. Sample containing both proposal outcomes yields exact ordinary 7/4 and weight ESS 8/5.

## Independent evidence and limits

`symbolic/stochastic_reference.py`: 72 exact finite path certificates using independent telescoping reference, 70 exact Fraction GBM paths (all trace values) with 150-digit mpmath terminal analytic reference, 77 exact importance ratio/centered variance fixtures, 5 symbolic moment identities. Includes wide coarse factor numerator, exact zero step, large dyadic weights, cancellation and near-constant variance, all-zero weights, singleton, malformed inputs, invalid block and range, overflow/underflow rejection, narrow and unsigned Julia data. All four executable ports consume common TSV. WL source/test delimiters checked but runtime absent; no claim executed. The WL fixture runner exits nonzero unless vendor-documented [ReportSucceeded](https://reference.wolfram.com/language/ref/TestReportObject.html) is true (all tests and no runtime failures); this fail-exit path is also unrun. Fraction references compare returned floating path/variance/SE at relative tolerance 5e−12 (min one subnormal unit), exact integer ratios/path identities exact.

`symbolic/stochastic_convergence.py`: empirical validation only, NumPy seeded generator 686900, 512 paths of 256 supplied quantized normal increments, horizon 1, μ=1/8, σ=1/2. Compare coupled coarsening blocks 1,2,4,8,16 against same path analytic GBM endpoint. Observed:

| dt | Euler RMSE | Milstein RMSE |
|---:|---:|---:|
| 1/256 | 0.014528597 | 0.00043732477 |
| 1/128 | 0.020359948 | 0.00084414922 |
| 1/64 | 0.028788049 | 0.0017876433 |
| 1/32 | 0.044101612 | 0.003843709 |
| 1/16 | 0.061172587 | 0.0071614074 |

Log-log fitted slopes 0.5263 / 1.0254, consistent with expected GBM strong orders on this specific tested dyadic grid; not general convergence theorem, and tick-quantization does not preserve exact Gaussian moments. Script reports signed errors and sample SE, not a claimed weak-convergence rate. No production RNG and no false distribution guarantee.

`lean/StochasticReference.lean`: actual exact Rat trace recurrence and coarsen block aggregate, terminal/QV/left/right/midpoint identities and nonnegative QV, nonmonotone coarsening counterexamples, dyadic integer numerator/factor equality, explicit path step length/initial node, analytic log exponent algebra, Euler/Milstein first/second moments and local correction variance with stated centered second/third/fourth increment moment assumptions (exact Gaussian moments for Milstein second moment, not inferred for quantized paths), exact finite importance expectation identity under nonzero proposal probabilities, self-normalized constant identity, exact centered variance numerator nonnegativity, equal-weight ESS and upper bound, independent finite product cross and two-draw variance algebra. No proof of actual FP, global stochastic convergence/strong/weak rates, general Brownian stopping, MCMC or random-number quality. Structural recursion; ports' complexity stated mathematically.

Remaining #68: general SDE/OU, diffusion/FP connection, exact OU transition, general strong/weak error theorem under regularity assumptions, continuously refined Brownian sampling and multidimensional/Stratonovich algorithms/UI. Remaining #69: rejection, MH/Gibbs/HMC, detailed balance/stationary kernel and mixing diagnostics, general proposals, importance weight log scaling and empirical uncertainty visualizations. GPU/SIMD deferred to real ensemble workload/hardware/benchmark; no accelerator claims.

## Executed gate

Exact base `a1914e525d302167e7937f2d822fa919a537513a`; Node 24.24.0 `npm test` 74/74; Python 3.12.16 `python3 -m unittest discover -s tests -p 'test_*.py'` 37/37; Rust 1.101.0 all nine `rustc --test rust/<file>.rs` 32/32; Julia 1.11.7 all `julia --startup-file=no tests/<file>.jl` 5742 assertions (5387 new). Both symbolic scripts executed and verified. All nine Lean modules compiled, final new module recompiled with 47 named theorem axiom checks (no sorryAx/errors/warnings), including ESS lower bound for nonnegative weights. `git diff --check` and Wolfram delimiter sanity check pass; WL not run.

Illustrative CPU-only Node timing (100 warm-ups, median of five batches, varied first input and consumed output): 4096-tick paired path certificate, block16 0.116104 ms/call (100/batch); 512 fine GBM steps, block8 0.140676 ms/call (100/batch); 128 weighted sample estimator 0.012216 ms/call (500/batch). No hardware acceleration, speedup or production workload claim.
