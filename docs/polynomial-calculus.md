# Polynomial calculus, interpolation and quadrature

The same small backend supports polynomial differential calculus, integration
and numerical approximation. This is a backend-only staged group for
[#28](https://github.com/TonyXTYan/MathKit/issues/28),
[#32](https://github.com/TonyXTYan/MathKit/issues/32),
[#33](https://github.com/TonyXTYan/MathKit/issues/33) and
[#34](https://github.com/TonyXTYan/MathKit/issues/34), not a finished set of labs.

```js
import { polynomialJet, polynomialIntegral } from './js/analysis/index.js';
import { newtonCoefficients, evaluateNewton, simpson } from './js/numerical-analysis/index.js';

polynomialJet([1, -3, 2, -1], 2); // { value: -5, first: -7, second: -8 }
polynomialIntegral([0, 0, 1], 0, 1); // 1/3
const nodes = [-1, 0, 2], c = newtonCoefficients(nodes, [0, 1, 9]);
evaluateNewton(nodes, c, 1.5); // 6.25
simpson(x => x**3, -1, 2, 6); // 3.75
```

## Algorithms and domains

Coefficients are in ascending order, p(x) = a₀ + a₁ x + ··· + aₘ xᵐ.
The non-empty vector [0] represents the zero polynomial. Trailing zero
coefficients are permitted. The numerical implementations accept finite real
numbers; JavaScript, Python, Rust and Julia calculate in binary64. Wolfram
Language also retains exact arithmetic for exact inputs. Numerical outputs
reject nonfinite intermediates instead of returning NaN or Infinity.

- `polynomialValue(a,x)` evaluates p by Horner's algorithm.
- `polynomialJet(a,x)` returns the value and first two derivatives without
  differencing. The descending coefficient loop updates e ← xe + 2d,
  d ← xd + v, v ← xv + aᵢ, starting at zero. These are p″, p′ and p.
  The loop is linear in the number of coefficients.
- `derivativeCoefficients(a)` returns [(i+1)aᵢ₊₁]; constants return [0].
  `antiderivativeCoefficients(a)` returns [0,a₀,a₁/2,…]. In binary64
  it conservatively refuses any nonzero coefficient whose division by an
  integer greater than one would produce a subnormal result or round to
  zero. This may refuse some exactly representable subnormal coefficients,
  but avoids silent severe relative errors when the primitive is evaluated
  on a wide interval. Exact Wolfram inputs retain exact normalisation.
- `polynomialIntegral(a,lo,hi)` integrates the polynomial exactly in real
  arithmetic. Instead of subtracting two potentially close primitive values
  F(hi)−F(lo), it carries the divided difference q of each Horner tail:
  q ← lo q + p, p ← hi p + cᵢ, where c normalises coefficients of F.
  Return (hi−lo)q. This avoids one source of endpoint cancellation; it
  does not eliminate poor conditioning, other underflow or overflow. The
  normalisation guard above also applies to this integral: for example
  p(x) = 2⁻¹⁰⁷⁴ x integrated from zero to binary64 10¹⁶² is about 2.47,
  even though its primitive coefficient 2⁻¹⁰⁷⁵ rounds to zero in binary64.
  This input is refused rather than returning zero. Equal limits give zero,
  reversed limits negate the exact result.
- `newtonCoefficients(nodes,values)` builds the divided-difference table in
  place, descending i for every order k: cᵢ ← (cᵢ−cᵢ₋₁)/(xᵢ−xᵢ₋ₖ).
  `evaluateNewton(nodes,c,t)` uses nested evaluation with factors (t−xᵢ).
  Use 1–512 finite distinct nodes in their supplied order. Duplicate nodes,
  inconsistent lengths and overflowing differences are rejected. Wolfram's
  duplicate-node check compares stored machine values rather than approximate
  `Equal`, so adjacent representable nodes remain distinct while duplicates
  are rejected. Exact rational nodes retain exact comparisons. The
  coefficient table takes n(n−1)/2 updates and uses linear storage.
  Interpolation is not regression: near-coincident nodes or large degrees
  can yield a very ill-conditioned result (the Runge phenomenon remains).
- `trapezoid(f,lo,hi,n)` and `simpson(f,lo,hi,n)` use 1–1,000,000 equal
  panels (even n for Simpson). The numerical grid is ascending, with exact
  supplied endpoints, and the sign is applied last. The realised grid must
  be strictly ascending, and each realised panel width divided by the
  intended spacing must differ from one by at most 10⁻⁸. A distinct but
  materially unequal grid is also unresolved: on [10¹⁶, 10¹⁶+6] with two
  panels, binary64 realises offsets 0, 4, 6 rather than 0, 3, 6. Equal-rule
  weights on that grid are invalid. Use a well-scaled variable, a different
  grid or higher precision if the guard rejects it. The relative threshold
  is a grid acceptance rule, not an integration error bound.
  Equal endpoints give zero without sampling f. Each samples n+1 finite
  function values, using a compensated weighted average before multiplying
  by interval width. For a nonzero sample, a weighted term that is subnormal
  or rounds to zero in binary64 is refused, instead of allowing a large
  interval width to amplify the lost precision. Exact Wolfram inputs
  retain exact weights and do not need this machine-range guard; its grid
  checks compare stored machine values, not approximate equality of
  large endpoints. Individual function evaluation, other underflow and
  cancellation remain subject to finite-precision limits. No absolute
  error guarantee is inferred from the number of panels.

For exact arithmetic, the trapezoid rule integrates every affine function
and the composite Simpson rule integrates every cubic polynomial. On a
quadratic with leading coefficient p, the trapezoid error (rule minus
integral) is np h³/6, where h is panel width. On x⁴, the Simpson error is
4m h⁵/15 for m two-panel blocks (n = 2m). Halving h and doubling the panel
count multiplies these respective errors by 1/4 and 1/16. General smooth
functions require derivative/error hypotheses; singular, discontinuous and
improper integrals are not warranted by these polynomial identities.

## Other backend entry points

[Python](../python/calculus.py), [Rust](../rust/calculus.rs) and
[Julia](../julia/calculus.jl) use the snake_case equivalents of the JavaScript
names. A jet is returned as (value, first, second). Rust returns `Result`;
Python and Julia raise an exception for rejected inputs. JavaScript throws
`RangeError`. [Wolfram Language](../wolfram/Calculus.wl) uses
`PolynomialValue`, `PolynomialJet`, `DerivativeCoefficients`,
`AntiderivativeCoefficients`, `PolynomialIntegral`, `NewtonCoefficients`,
`EvaluateNewton`, `CompositeTrapezoid`, `CompositeSimpson` and returns
`$Failed` for rejected data.

[SymPy](../symbolic/calculus.py) independently differentiates, integrates,
interpolates and sums the exact local panels; it checks the shared
[17 fixtures](../tests/calculus-fixtures.tsv) using rational arithmetic
against decimal-rendered reference values, including ordinary non-binary
grid spacing and reversed limits. It also checks exact adverse-scale
references separately: the shifted affine rule would integrate to 18
on its intended grid, and the tiny coefficients and wide intervals above
have ordinary-sized exact integrals. The numerical suites share a
1e−12 absolute/relative scale tolerance and additionally check error ratios,
reversed and zero-width intervals, cancellation, overflow, materially unequal
grids, and subnormal or lost normalised/weighted terms.

## Lean: algorithm and characteristics

[Lean](../lean/Calculus.lean) formalises exact structural algorithms and
certifiers. Its 25 checked theorems cover:

- Horner jet equality with separate coefficient-weighted derivative values,
  finite coefficient visits and linear visit count;
- coefficient normalisation for the primitive with nonzero divisors, and
  the Horner divided-difference identity giving the signed integration
  formula without subtracting close endpoint evaluations;
- exact Newton two-node update, nested evaluation append/product invariant,
  preservation of earlier interpolation nodes and a next-node residual
  certificate; triangular divided-difference work count;
- local and composite exactness for trapezoid/Simpson, telescoping panel
  sum, exact quadratic/quartic error and refinement ratios.

The proof of general divided-difference table equivalence to the
incremental Newton certificate remains separate work. The composite exact
model sums local panels; shared-node weights and compensation in the
binary64 implementation are numerical, not machine-arithmetic proofs.
The numerical grid and subnormal-range guards are tested, not proved by
these exact-arithmetic identities. No full smooth-function quadrature
bound or floating-point stability guarantee follows from them. Structural recursion
terminates; the numerical loops have the stated finite panel/node bounds.

## Execution record and scope

Local checks on the branch implementation, against the recorded main
base, executed with Node 24.24.0, Python 3.12.16 with SymPy 1.14.0, Rust 1.101.0,
Julia 1.11.7 and Lean 4.36.0 (the existing mathematical physics library's
toolchain version; no new repository pin):

| Check | Result |
| --- | --- |
| `npm test` | 74 tests passed, including existing local site-build checks |
| `python3 -m unittest discover -s tests -p 'test_*.py'` | 37 tests passed |
| `python3 symbolic/calculus.py` | All 17 exact shared fixtures and adverse-scale reference checks passed |
| `rustc --test rust/calculus.rs -o /tmp/calculus && /tmp/calculus` | 4 groups passed; all 9 Rust modules, 32 tests passed |
| `julia --startup-file=no tests/calculus.jl` | 114 assertions passed; all 9 Julia suites, 469 assertions passed |
| `lean lean/Calculus.lean`, all existing Lean files | 25 new theorems, 104 total, all modules compiled |
| Lean `#print axioms` on each of the 25 new theorems | Only propext, Classical.choice and Quot.sound; no sorryAx |
| `wolframscript -file tests/calculus.wl` | Implementation and tests supplied; **not run** because the licensed runtime is unavailable |

The operations in this group are single-point scalar kernels, bounded
interpolation setup or user-supplied scalar numerical integrands. No batch
array/GPU kernel is introduced; SIMD/GPU execution and benchmarks are
not applicable to the scoped interface. A future batched grid API can
reasonably be accelerated and benchmarked. No performance claim is made.

These are partial issue obligations. Symbolic function ASTs, generic
calculus and improper integrals, general series/Taylor remainder and
convergence tools, root solvers, piecewise interpolation and adaptive
quadrature are still open as applicable. Existing implicit derivatives
and Newton infrastructure remain separate. No lab UI, GitHub Pages
activation, default-branch change or issue closure is included.
