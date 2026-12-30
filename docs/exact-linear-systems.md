# Exact linear systems and maps

Backend milestone for #16 (geometric linear maps) and #31 (linear systems and bases).
This is not the complete lab, nor a replacement for the existing floating-point
`solveLinear` square solver.

## Contract

`exactLinearSystem(A,b)` (JS), `exact_linear_system` (Rust/Python/Julia),
`ExactLinearSystem` (Wolfram) accepts rectangular matrices of 1–6 rows and 1–6
columns, and matching right-hand sides. Inputs are integers between −1000 and
1000 inclusive; Julia uses its native matrix notation, Rust uses signed i64
rows, and all other ports use arrays/lists of rows. Invalid, ragged or empty
inputs are rejected. The reference uses exact rational arithmetic, not numerical
rank thresholds. Rational outputs are canonical strings (`"0"`, `"-3/7"`,
denominator positive; no `/1`). Indices are zero-based even in Julia and Wolfram.
Rust uses checked i128 arithmetic with reduced fractions and cross-cancellation;
if an intermediate exceeds its capacity it returns an error rather than rounding.
The other ports use arbitrary-precision exact integers/rationals.

```js
import { exactLinearSystem, exactMap2 } from '@tonyxtyan/mathkit/linear-algebra';
const s = exactLinearSystem([[1,2,3],[2,4,6]],[4,8]);
// rank=1, pivots=[0], free=[1,2], particular=["4","0","0"]
// kernel=[["-2","1","0"],["-3","0","1"]]
exactMap2([[0,-2],[1,0]],[2,3]);
// {image:["-6","2"], determinant:"2"}
```

The algorithm starts with `[A | b | I_m]`, scans coefficient columns left to
right, picks the first nonzero pivot at or below the next pivot row, swaps,
normalises and eliminates above and below that pivot. It does not pivot in the
right-hand side or identity block. No input mutation. Endpoints:

- `rank`, `pivots`, `free`: exact coefficient rank and partition of column indices.
- `operations`: deterministic trace of non-identity elementary operations.
  Each record is `["swap",rowA,rowB]`, `["scale",row,factor]` or
  `["subtract",target,pivot,factor]`. All index/factor fields are strings:
  scaling multiplies the row by the stated factor, subtraction removes the
  factor times the pivot row from the target. Replay on [A|b|I] reproduces
  both `reduced` and `left`. Omitted identity operations do not change results.
- `reduced`: the coefficient RREF with its transformed RHS, **not** necessarily
  RREF of the fully augmented matrix when inconsistent (e.g. two contradictory
  rows can retain nonzero RHS).
- `left`: the invertible elementary row-action matrix E, with
  `reduced = E [A | b]`. It is not a numerical inverse of A.
- `kernel`: one vector per free column, with that free coordinate 1 and all
  other free coordinates 0; the pivot coordinates are the negated RREF
  coefficients. Always available, including for inconsistent ax=b.
- `particular`: zero-free-coordinate solution or null/None/nothing.
- `witness`: if inconsistent, the corresponding row y of E, with
  yᵀA=0 and yᵀb≠0. Otherwise null/None/nothing. Thus no solution if such a
  witness exists. For consistent equations, every solution is the particular
  vector plus an arbitrary linear combination of the kernel vectors.

The column scan visits at most n columns and consumes at most min(m,n) pivots.
With m rows and n+m+1 augmented columns, the arithmetic-operation count is
O(m(n+m)min(m,n) + mn), space O(m(n+m)); integer bit-complexity is not included.
No floating tolerance or conditioning claim applies to this exact reference.
Numerically rank-deficient decimal matrices need a distinct, scaled numerical
method rather than rounding them into this integer contract.

`exactMap2` / `exact_map2` / `ExactMap2` returns the exact image of an integer
column vector and signed determinant of a 2×2 integer matrix under the same
input bounds. Determinant sign is orientation, magnitude is area scale, zero
is a collapsed area. Matrix composition means applying the right-hand map first.
The exact system solver supplies change-of-basis coordinates when given a basis
as columns and a vector as RHS.

## Evidence and proof boundaries

The deterministic corpus in `tests/linear-algebra/exact-fixtures.txt` is
generated and checked by `symbolic/exact_linear.py`. It includes zero rank,
pivot swaps, inconsistent and rectangular systems, near-singular **integer**
matrices, rational outputs, varied row/column counts and seeded bounded examples.
SymPy independently computes RREF, kernel and particular solutions, composes
elementary matrices and checks invertibility of E and coefficient RREF.
Every executable port test compares all result fields, including witness,
trace and left-transform strings, exactly (zero tolerance). The 2D tests check map images,
singularity and composition. Wolfram is optional.

`lean/ExactLinear.lean` proves exact-field row scaling and subtraction via
dot-product recursion, preservation of the solution set for elementary row
steps and their finite trace, an executable replay over indexed rows and its
validity-conditioned correctness (including a concrete shared fixture), nonzero-normalisation and pivot cancellation,
the reduced-coordinate constructor and its uniqueness, canonical unit-vector
kernel entries, the conditional pivot/free count and column-fuel decrease,
weighted-residual contradiction, and 2D composition, inverse, determinant
multiplicativity and signed area. These are the algebraic steps of the actual
reference and a reduced-coordinate certificate model. Full proof of automatic
pivot search producing canonical RREF and invertible E for every input, the
formal dimension theorem using Mathlib, the fixed-width Rust overflow bound,
and machine-code equivalence remain unproved. The scan count is a statement
about a certified pivot/free partition, not by itself a proof of rank-nullity
for an arbitrary matrix. Exact computations and finite tests are separate
from those general proofs.

There is no suitable GPU/SIMD workload in this small, branch-dependent
arbitrary-precision reference algorithm. Do not infer a performance advantage
or accelerator coverage. Large floating QR/SVD, numerical rank, conditioning,
degenerate eigendirections, PCA/least-squares and UI visualisation remain
future milestones. No lab or Pages changes are included.

## Reproduction

```sh
npm test
python3 -m unittest discover -s tests -p 'test_*.py'
python3 symbolic/exact_linear.py
rustc --test rust/exact_linear.rs -o /tmp/exact-linear-test
/tmp/exact-linear-test
julia --startup-file=no tests/exact_linear.jl
lean lean/ExactLinear.lean
# Optional with a licensed executable:
wolframscript -file tests/exact_linear.wl
```

Run with Node >=22; this stage uses the existing mathematical-physics Lean
toolchain v4.36.0. No new dependency pin or build architecture is added.

Verified locally with Node 24.24.0, Python 3.12.16/SymPy 1.14.0,
Rust 1.101.0, Julia 1.11.7 and Lean 4.36.0. Full repository tests: Node 73,
Python 36, Rust 31, Julia 405 assertions. 42 independent exact SymPy
fixtures matched all four executed computational ports; all nine Lean modules
compiled and all 37 new theorem axiom checks used only ordinary Lean axioms
(propext, Classical.choice, Quot.sound) or none, no sorryAx. Wolfram Language
port and tests are present but unrun: no Wolfram runtime was available. Hosted
CI status is separate from these local results.
