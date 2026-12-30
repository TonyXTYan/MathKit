# Finite probability and Markov chains

This backend group supports selected parts of
[#39](https://github.com/TonyXTYan/MathKit/issues/39) and
[#38](https://github.com/TonyXTYan/MathKit/issues/38). It does not implement
the interactive labs or change their publication status.

```js
import {
  finitePMF, finiteCDF, quantile, finiteMoments, seededSamples,
  sampleStatistics, markovPropagate, stationaryDistribution, hittingTimes,
} from './js/probability/index.js';

finitePMF([0,1,2], [1,2,1]); // [0.25, 0.5, 0.25]
finiteCDF([0,1,2], [1,2,1]); // [0.25, 0.75, 1]
quantile([0,1,2], [1,2,1], .25); // 0 (inclusive quantile threshold)
finiteMoments([0,1,2], [1,2,1]); // {mean:1, variance:0.5}
const {values, seed} = seededSamples([0,1], [1,3], 42, 20000);
sampleStatistics(values); // empirical mean 14979/20000, variance and standard error

const P = [[.8,.2],[.3,.7]]; // rows: current state, columns: next state
markovPropagate(P, [1,0], 2); // [0.7, 0.3]
stationaryDistribution(P); // approximately [0.6, 0.4]
hittingTimes(P, 1); // [5, 0], in steps, state indices are zero-based
```

## Finite distributions

Support is a non-empty strictly increasing array of unique finite real
values (at most 4096). Supply one nonnegative finite weight per point,
with at least one weight positive. `finitePMF` divides weights by their
largest value and uses a compensated sum before normalising. This
avoids overflow for, e.g., [10³⁰⁸,10³⁰⁸]. A positive weight whose
normalised probability is subnormal or rounds to zero is conservatively
rejected (binary64 minimum normal probability is 2⁻¹⁰²²). Even a nonzero
rounded subnormal can have a large relative error that a later moment
calculation amplifies. For weights [2,3·2⁻¹⁰⁷⁴] on [0,10¹⁶²], the exact
variance for the supplied binary64 values is about 7.41, but normalising
in binary64 would round the tiny probability upward by one third. Refuse
that case rather than return the wrong variance. All main numerical
implementations use binary64; Wolfram Language uses numeric evaluation.
For discrete ordering of machine inputs in the Wolfram port, comparisons
use the stored machine values recovered with `SetPrecision[x, Infinity]`,
not approximate comparisons. Wolfram's
[Greater documentation](https://reference.wolfram.com/language/ref/Greater.html)
explains its tolerance near machine equality; support ordering, CDF thresholds,
quantile endpoints, half-open sampling edges and sample extrema therefore
need strict stored-value comparisons. The arithmetic continues with the
original numerical values; exact integers and rationals used in comparisons
are not rounded by this comparison helper. This prevents adjacent
representable support points (e.g. 10¹⁶ and 10¹⁶+2) from being treated as
one threshold. It also preserves the distinction between a quantile just
below one and the endpoint at one. The stored-value change is not a
higher-precision arithmetic guarantee. Formal identities concern exact
rationals, not rounded probabilities.

`finiteCDF` returns a nondecreasing cumulative array with terminal
edge exactly one. Zero-mass bins keep the previous edge, while positive
masses too small to distinguish adjacent binary64 endpoints can still
have a repeated CDF edge. `cdfAt` is right-continuous; below or above
finite support it returns zero or one. The quantile u ∈ [0,1] is
the first support point whose CDF is at least u for 0<u<1. At 0 or 1,
return the low/high endpoint of *positive* support, even when a
floating-point prefix has rounded to one before the last positive bin.

`finiteMoments` returns the expectation Σpᵢxᵢ and population variance
Σpᵢ(xᵢ−μ)². It uses compensated sums. For the variance it translates
the positive support by an overflow-safe midpoint, computes the mean
of the translated values and subtracts that local mean, then scales
each deviation by √pᵢ before squaring. The returned expectation uses
the direct weighted sum, so a near-zero mean is not lost by subtracting
two large translated quantities. Zero-mass atoms are skipped before
calculating deviations. This avoids a rounded absolute mean spoiling
variance: [10¹⁶,10¹⁶+2] with equal weights has exact variance 1, even
though its exact mean is not representable in binary64.

`sampleStatistics` uses a compensated two-pass centred calculation
instead of updating deviations around a rounded absolute mean. It
returns count, mean, unbiased sample variance (n−1 denominator) and the
estimated standard error of the sample mean √(s²/n), evaluated as
√s²/√n to avoid premature underflow. For n=1 the last two are absent/null.
Both orders of the two-point example above give sample variance 2 and
standard error 1. Empty/nonfinite samples, nonfinite intermediate
deviations or sums, and nonconstant data whose resulting variance is
subnormal or zero are refused; a genuine constant sample has variance
zero. These are conservative range and centring safeguards, not a
general relative error bound for all floating-point inputs. Distributions
with extreme cancellation may still require higher precision, including
reconstructing a near-zero sample mean by adding the local mean to the
origin. The uncertainty interpretation
assumes independent samples of finite variance; it is **not** an
assertion of independence of the deterministic reference PRNG, or a
proof of the LLN or CLT. The sample mean is an estimate rather than an
exact analytic expectation.

`binomialPMF(n,p)` supports integer 0≤n≤512 and 0≤p≤1, including
point-mass endpoints. Start relative weight one at mode
min(n,⌊(n+1)p⌋), then evaluate adjacent ratios away from the mode:
`wₖ₊₁/wₖ = ((n−k)/(k+1)) (p/(1−p))`
and its reciprocal on the lower side. Normalise the finite weights.
This avoids directly forming factorials and tiny complete products;
when a theoretically positive term underflows to zero or normalisation yields a subnormal probability, reject the requested
range rather than silently truncate the tail. Bernoulli is n=1. These
are finite distributions; infinite-support geometric/Poisson and
continuous uniform/exponential/normal models remain separate work.

## Reference seeded sampling

`nextSeed` implements the exact 32-bit modular recurrence
s′=(1664525s+1013904223) mod 2³², seed in [0,2³²−1]. It is a transparent
portable **teaching reference, not a cryptographic random generator**,
and no high-quality randomness or independence guarantee is asserted.
At each draw form u=s′/2³², then binary-search for the first CDF edge
*strictly greater* than u (half-open intervals). This distinction from
the inclusive quantile avoids choosing an empty mass interval at an
exact boundary. The uniform has only 32-bit resolution: intervals
below that grid need not be observed at all. The design deliberately
returns the final seed, so a paused experiment can resume exactly.

`seededSamples` accepts 0–1,000,000 draws and returns samples plus
final seed. The shared fixture tests include zero-mass bins, both
extreme seeds and exact categorical outcomes. In the deterministic
20,000-draw demonstration with seed 42 and weights [1,3], all four
executed numerical backends obtain 14,979 successes and final seed
3,974,182,858. The observed fraction 0.74895 is within five nominal
IID standard errors of 0.75. That is a transparent diagnostic of
this particular run, not a statistical quality certificate.

## Finite Markov chains

A matrix P has 1–128 states, rows from current state and columns to
next state, with finite entries in [0,1]. Each row, and each initial
distribution, must have a compensated sum within 10⁻¹² of one;
normalise that small numerical discrepancy. Graph edges exist when
a normalised transition is strictly positive, not when it exceeds a
visual tolerance. The exact distribution update is p′ⱼ=Σᵢ pᵢPᵢⱼ.
`markovStep` performs one step; `markovPropagate(P,p,k)` repeats
it for 0–10,000 steps, limited also by k·states²≤20,000,000. The
calculation is a row-vector matrix product, with renormalisation for
roundoff. `markovPath(P,start,seed,k)` is a deterministic sample
path of up to 1,000,000 transitions, including its initial state
and final seed. All public state indices are zero-based, including
Julia and Wolfram Language, whose internal array indices are one-based.

`classifyMarkov` checks forward and reverse reachability on positive
edges. For irreducible chains, BFS distances d from state 0 give the
period gcd over |d(i)+1−d(j)| for positive edges i→j. Period one
is aperiodic. The function returns irreducibility, period and aperiodic
status; for reducible chains period and aperiodicity are absent, not
guessed globally. A two-cycle is irreducible and periodic: its
stationary distribution exists but a point mass alternates.

`stationaryDistribution` deliberately supports only irreducible chains.
The unique exact solution solves (Pᵀ−I)π=0 plus Σπ=1. It uses the
existing dense scaled-pivot solver ([implicit methods](implicit.md)),
replacing the final row with the normalisation equation. Diagonal
terms use −Σⱼ≠ᵢPᵢⱼ instead of rounded Pᵢᵢ−1, retaining rare transitions.
Reject a numerical result with nonpositive components, values above
one beyond tolerance, solver failure or absolute stationary residual
above 10⁻¹⁰. A small residual is not a general forward-error bound,
especially near reducibility. Reducible chains require closed-class
decomposition before any choice of stationary distribution; do not
report an arbitrary one here.

`hittingTimes(P,target)` returns expected first hitting steps, zero
at target and null/None/nothing/Null where the expectation is infinite.
First identify states unable to reach the target and propagate that
bad classification backwards along positive edges, without passing
through the already-hit target. A state that can reach a non-hitting
state before its first hit has positive probability of never hitting,
hence infinite expectation. For remaining non-target states solve
(I−Q)h=1 via the existing scaled-pivot solver, using the sum of
off-diagonal probabilities for the diagonal to avoid cancellation.
Reject unjustified or inaccurate finite results. The residual check
uses Σⱼ≠ᵢPᵢⱼ(hᵢ−hⱼ)=1 with tolerance 10⁻⁸ times the absolute term scale.
A rare transition 10⁻²⁰ can therefore produce a finite reference
hitting time of 10²⁰ steps even when subtracting Pᵢᵢ from one loses
that transition in binary64. This remains a checked floating-point
solve, not a general exact forward-error certificate.

Normalization, cumulative sums, and moments take linear work; each
sample after CDF construction uses a logarithmic binary search.
Matrix steps use quadratic work; the graph checks and period scan
use quadratic work on the bounded dense matrix, and backward bad-set
closure and dense solves are at worst cubic. These scalar/bounded
interfaces have no batch-array GPU/SIMD kernel here; no performance
claim. Large independent ensembles or sparse bulk chains are valid
future acceleration and benchmarking targets, not implied by this
draft.

## Other entry points and evidence

[Python](../python/probability.py), [Rust](../rust/probability.rs)
and [Julia](../julia/probability.jl) expose snake_case equivalents,
with results such as (mean, variance), (values, seed), and
(irreducible, optional period, optional aperiodic). Sample statistics
are (count, mean, sample variance or absent, standard error or absent).
In Julia a transition matrix may be a numeric matrix or row-vector
list. Rust's typed seeds are u32 and its state/count arguments are
usize; it returns `Result`. JavaScript, Python and Julia raise
exceptions for rejected input. [Wolfram Language](../wolfram/Probability.wl)
exposes FinitePMF, FiniteCDF, FiniteCDFAt, FiniteQuantile, FiniteMoments,
FiniteSampleStatistics, NextSeed, SeededSamples, BinomialPMF,
MarkovStep, MarkovPropagate, MarkovPath, ClassifyMarkov,
FiniteStationaryDistribution and FiniteHittingTimes, returning
`$Failed` for rejected inputs.

The independent [SymPy reference](../symbolic/probability.py) uses rational
normalisation and sums, the binomial closed formula, exact integer RNG
steps, exact matrix powers and independent finite reachability and linear
system calculations. It checks 34 shared [fixtures](../tests/probability-fixtures.tsv)
and can regenerate them with `--write-fixtures`. Numerical implementations
compare numeric fixture entries to a 10⁻¹² absolute/relative tolerance,
with exact integer outcomes and final seeds; exact rational adverse-scale checks and supplementary regressions cover large offsets, sample order, under-resolved probabilities and variance; other checks cover invalid
data, finite mass, stationary residuals, deterministic cycles, infinite
hitting times, rare transitions, and sample uncertainty. The Wolfram suite
also includes adjacent-machine-value support, CDF and quantile
regressions, and a deterministic RNG draw exactly at 1/2 tested against
an equal edge and a slightly larger edge (including Markov paths). These
regression inputs have been cross-checked against the executed JavaScript
and Python ports. The Wolfram runtime itself is unavailable, so the
Wolfram checks remain supplied and unrun.

[Lean](../lean/Probability.lean) compiles 36 exact algorithm and
characteristic theorems: normalisation and mass/nonnegativity,
cumulative endpoint and half-open inverse-CDF witness using structural
selection (the runtime binary-searches equivalent cumulative edges),
modular RNG state bounds, independent binomial convolution support and
normalisation with an exact adjacent identity underlying mode-outward
evaluation, variance nonnegativity, expectation and variance translation identities underlying the centred calculation, and the Welford update identity (an alternative exact algorithm, not the numerical implementation),
finite row-stochastic propagation invariants and stationary iteration,
nonnegative/monotone truncated hitting and an exact Bellman upper-bound
certificate, the geometric residual for a one-state transient,
a periodic two-state counterexample, and exact two-state stationary
and mixing factor. All structural recursions terminate. For the
two-state matrix with off-diagonal rates a,b and a+b≠0, deviation
from b/(a+b) is multiplied by (1−a−b)^k after k steps.
The proof does not establish general graph classification correctness,
linear-solver numerical error, general Markov convergence/hitting-time
equality under infinite limits, arbitrary floating-point equivalence,
LLN/CLT, or PRNG period/independence. These remain explicit boundaries.

## Execution record

Tests executed with Node 24.24.0, Python 3.12.16 and SymPy 1.14.0,
Rust 1.101.0, Julia 1.11.7 and Lean 4.36.0 (existing mathematical
physics library toolchain version; no new repository pin).

| Check | Result |
| --- | --- |
| `npm test` | 74 tests passed, including existing local site-build checks |
| `python3 -m unittest discover -s tests -p 'test_*.py'` | 37 tests passed |
| `python3 symbolic/probability.py` | 34 exact fixtures and adverse-scale references passed |
| `rustc --test rust/probability.rs -o /tmp/probability && /tmp/probability` | 4 new groups and 4 reused implicit tests passed; full 9 Rust modules, 36 executed tests (32 distinct) |
| `julia --startup-file=no tests/probability.jl` | 154 new assertions passed; all 9 Julia suites, 509 assertions passed |
| `lean lean/Probability.lean`, all other Lean modules | all compiled; 36 new theorems, 115 total |
| Lean `#print axioms` for each new theorem | no axioms beyond propext, Classical.choice and Quot.sound; no sorryAx |
| `wolframscript -file tests/probability.wl` | supplied but **not executed** (licensed runtime unavailable) |

The remaining scope includes continuous/infinite-support distributions,
conditional/Bayes and inference tools, general CLT/LLN theorem work,
full random-walk scaling, eigenmode analysis, general reducible stationary
classes and rigorous general chain convergence/error bounds. No UI,
GitHub Pages activation, default branch modification or issue closure
is included.
