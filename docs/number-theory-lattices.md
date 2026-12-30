# Exact continued fractions and planar lattices

Bounded backend slice of #87; no UI or Pages deployment, operational cryptography,
general Diophantine solver or high-dimensional lattice reduction.

[JavaScript](../js/algebra-number-theory/number-theory-lattices.js),
[Python](../python/number_theory_lattices.py), [Rust](../rust/number_theory_lattices.rs),
[Julia](../julia/number_theory_lattices.jl), [Wolfram](../wolfram/NumberTheoryLattices.wl),
[Lean](../lean/NumberTheoryLattices.lean).

## Rational continued fractions

`continuedFraction(a,b)` (JS; snake case in Python, Rust and Julia;
Wolfram `ContinuedFractionRows`) accepts integers −10⁶≤a≤10⁶, 1≤b≤10⁶.
Returns a list of rows `[partialQuotient,p,q,errorNumerator,errorDenominator]`.
No need for prior reduction: each q>0; final p/q=a/b in lowest terms.
Floor division of signed n by positive d gives k=⌊n/d⌋ and r=n−kd,
0≤r<d. Repeat with (d,r) until r=0. This is the Euclidean algorithm,
not a duplicate standalone gcd API. With p₋₂=0,p₋₁=1 and q₋₂=1,q₋₁=0,
the convergents are pᵢ=kᵢpᵢ₋₁+pᵢ₋₂ and qᵢ=kᵢqᵢ₋₁+qᵢ₋₂.
The error is exactly |aq−bp|/(bq), not necessarily reduced. Adjacent
convergents have determinant ±1; for every nonfinal row,
|a/b−pᵢ/qᵢ|≤1/(qᵢqᵢ₊₁). This follows from the positive remaining
tail ratio r/s≥kᵢ₊₁ and adjacent determinant:
a/b=(pᵢr+pᵢ₋₁s)/(qᵢr+qᵢ₋₁s), with s>0.
The final error numerator is zero. No floating approximation to arbitrary
irrational inputs or claims about arbitrary Diophantine equations.

Example: −13/8 yields partial quotients (−2,2,1,2), convergents
−2/1, −3/2, −5/3, −13/8. Floor division, not truncation toward zero,
is required for negative rationals.

## Planar integer lattice

`reduceLattice(a,b)` (Wolfram `ReduceLatticeBasis`, snake case elsewhere)
takes two independent integer 2-vectors, each coordinate between −10⁴
and 10⁴. Vectors are columns. Reject dependent or invalid input. Swapping
the shorter vector into u first, test

```
||u||² ≤ ||v||² and |2 u·v| ≤ ||u||².
```

If true, return the Gauss reduced basis. Otherwise subtract k u from v
with k=⌊(2u·v+||u||²)/(2||u||²)⌋. This rounds nearest with ties toward
positive infinity; boundary equality is already reduced and is not
subtracted. Each actual subtraction strictly decreases integer squared
norm of v, while swapping preserves the sum of norms. Hence the
unbounded exact algorithm terminates; the implementation additionally
caps subtractions at 128 and rejects exhaustion (not a proven uniform
128-step bound). Returns:

- `basis=[u,v]`, ordered by nondecreasing squared norm;
- `transform=[col1,col2]`: integer unimodular U with B=A U,
  obtained by Cramer's rule from the original A=[a,b]. Determinant ±1
  follows from the swap/subtraction operations, so the lattice is unchanged.
- `determinant`: signed determinant D of B.
- `reciprocalNumerators` and positive common `reciprocalDenominator=|D|`;
  columns G are represented exactly, with BᵀG=I. No 2π factor: multiply
  by 2π for the physics convention. Signed orientation remains in D.
- `steps`: count of actual norm-decreasing subtractions (swaps not counted).

All operations use exact bounded integers. For CF, convergent numerator
magnitudes and denominators ≤10⁶ (first negative floor magnitude ≤10⁶),
so error-product magnitudes ≤2×10¹². For Gauss reduction, input squared
norm ≤2×10⁸ and never increases beyond the maximum input squared norm;
coordinates stay within √(2×10⁸)<14143. Dot/determinant products and
rounding numerator stay within 6×10⁸; k is bounded by 14143, so intermediate
coordinate products are below 2.1×10⁸. These are safely representable
integer operations in binary64 and i64; positive-denominator division
before floor has the noninteger separation needed at these bounds.
Cramer's divisions are integers via unimodularity. No generic unbounded
integer API or architecture dependency. Julia validates signed/unsigned
inputs before Int64 conversion. JavaScript canonicalises signed zero.

Example: the almost parallel vectors (10000,9999),(9999,9998) reduce
to (0,−1),(1,0), with three subtractions; the reciprocal basis equals
the result for this orthonormal basis. The orientation may change, not
the lattice.

## Verification scope

The independent [SymPy oracle](../symbolic/number_theory_lattices.py)
uses SymPy continued fractions/convergents, exact fractions and matrices,
validates adjacent determinant and exact error bound, independently
checks basis transform and reciprocal identities and exhaustively
enumerates physical lattice points for small-magnitude bases to check
the two successive minima. 1,482 rational cases, 687 nonsingular lattice
cases, 506 independent exhaustive minima checks, 245 portable fixtures. 129
dependent bases rejected.
Observed maximum Gauss steps 10 (near-dependent Fibonacci bases) (not a worst-case bound).

Lean actual Euclidean floor step, convergent recurrence and determinant,
positive-tail error certificate, exact nearest quotient interval,
strict descent and nonnegative norm potential, fuel-bounded Gauss
reference with reduced-output and determinant certificate theorems,
determinant preservation and
reciprocal/Cramer formulas. Proofs are over exact integers; no claim of
formal JS floating-point execution or all possible shortest-vector
algorithms. Scalar bounded work; GPU/SIMD not suitable here and no
acceleration claim. Wolfram source test runner uses ReportSucceeded;
actual runtime unavailable.

### Executed checks

* `npm test`: 72 passed (2 new). Python `python -m unittest discover -s tests -p 'test_*.py'`: 35 passed (2 new).
* `rustc --test rust/<module>.rs` over all standalone Rust modules,
  default and explicit 2021 editions: 30 tests passed per edition.
* Julia 1.11.7 all baseline tests and new lattice tests passed:
  616 total assertions (261 new, final fixture set rerun).
* Lean 4.36.0 all modules compile; 24 new theorem axiom reports,
  standard propext/Classical.choice/Quot.sound or none; no sorryAx.
* `python symbolic/number_theory_lattices.py` independent exact SymPy
  checks and exhaustive enumeration passed. Wolfram not executed.
