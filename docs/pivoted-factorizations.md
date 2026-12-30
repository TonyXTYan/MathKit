# Bounded pivoted LU, economy Householder QR and projection

Depth pass A1 for #31, #26, #22. Real finite numerical reference,
not an exact rank oracle, minimum-norm rank-deficient solver, general
Banach/Hilbert space theorem, unbounded operator solver or UI. Existing
main `solveLinear` is unchanged. The separate exact elimination
(#101), small SVD/minimum norm (#105), SPD LDL (#119) and sparse kernels
remain their own APIs. This main-based branch has no unmerged imports.

[JavaScript](../js/linear-algebra/pivoted-factorizations.js),
[Python](../python/pivoted_factorizations.py),
[Rust](../rust/pivoted_factorizations.rs),
[Julia](../julia/pivoted_factorizations.jl),
[Wolfram](../wolfram/PivotedFactorizations.wl),
[Lean](../lean/PivotedFactorizations.lean).

## Domain and scaling

Row-major real matrix, 1≤m,n≤128, finite binary64 entries, |value|≤10¹⁰⁰.
Nonzero original input magnitude must be ≥10⁻²⁰⁰. Matrix is divided
by max absolute entry (`scale`, or one for zero matrix). Independently
scale the right-hand side by its own maximum. Normalised nonzero
input magnitude below 10⁻¹⁰⁰ is rejected conservatively; this avoids
a silently vanishing contribution when squaring or multiplying
extremely disparate scales. Invalid/ragged shapes, booleans, nonfinite,
subnormal input, unresolved arithmetic or checked underflow/overflow
raise an error. Python accepts builtin int/float, Julia bounded real
integer/float (validates before Float64 conversion), JS numbers,
Rust f64. Wolfram source accepts real/integer inputs converted to machine
precision; unrun. Exactness of original arbitrary-precision integers
is not promised by a binary64 API. Python validates then converts
integers to float before selecting the scale and pivot, so adjacent
integers at ±2⁵³ that coincide in binary64 produce stored-value ties
consistent with the other ports. Values of a solved coefficient can
exceed the input bound if still finite normal binary64.

All returned U/R are factors of the **scaled** matrix S=A/scale.
L/Q are dimensionless. To reconstruct original A, multiply by scale
after factor multiplication and inverse permutation, checking
overflow, not by interpreting scaled R/U as actual A. Dot products use
Neumaier compensated sums of binary64 products; stable iterative
hypot norms avoid direct unscaled sum of squares. Nonzero subnormal
or underflow-to-zero product/division is explicitly rejected; exact
zeros are admitted. It is still floating point, not exact dot products
or a proven FP backward-stability bound.

The numerical rank tolerance is relative to ||S||_F:
threshold=rankTol*||S||_F, default max(m,n)*machine epsilon,
allowed machine epsilon ≤rankTol≤0.5. QR counts leading |Rᵢᵢ|>threshold;
a later large diagonal after a small one or any diagonal within
[threshold/2,2threshold] marks `ambiguous` (zero threshold treated
separately for zero matrix). Rank is a numerical diagnostic, not exact
rank, singular-value rank or a strong RRQR theorem. A solver refuses
ambiguity even when the reported leading rank is full. Near threshold
binary64 ports may differ on the precise count; ambiguity is explicit.

## Pivoted LU

`pivotedLU(A,tol?)` accepts a square matrix. At elimination step k
choose the row with largest absolute entry in column k from rows k…n−1,
first on exact stored ties. Swap the active rows and all already
computed columns of L, maintain a 0-based row-permutation list
`permutation` (row i of S[p,:] is original row p[i]), signed
`parity` and selected positions `pivots`. L unit lower triangular,
U upper triangular. An identically zero active column is skipped;
subsequent pivots proceed. The exact algebraic relation is
P S=L U, det(A)=parity*scale^n*∏Uᵢᵢ (if nonzero, no direct huge
determinant product supplied). LU diagonal counts are **not** a
general rank estimate when pivots vanish. `fullRank` means all pivots
are above threshold and not ambiguous. Even singular LU returns
factors/diagnostics when arithmetic remains resolved.
`factorResidual` is ||P S−L U||_F/||S||_F, zero for a zero matrix. `growthFactor` is the largest absolute
intermediate elimination entry divided by the largest original scaled
entry (zero for zero matrix), including the initial matrix. A large
growth factor does not invalidate the algebraic factor relation, but
warns of potentially unreliable triangular solving.

`solvePivotedLU(A,b,tol?)` requires unambiguous full pivot rank.
Permute independently scaled b, forward substitution in L and back
substitution in U; rescale coefficients by bscale/scale. No explicit
matrix inverse. The factor exposes `solveBackwardTolerance=64*n*eps`;
if the recomputed direct-solve normwise backward error exceeds this
policy threshold (or is undefined), the solve explicitly fails rather
than return an unreliable solution. The factor remains inspectable.
This is a conservative numerical acceptance gate, not a theorem that
partial pivoting is backward stable for all matrices. In the Wilkinson
growth matrix with diagonal and last column one, strictly lower entries
−1, b=A·ones, n=32 and 64 exhibit growth 2³¹ and 2⁶³. The direct solve
is rejected; n=16 passes with growth 2¹⁵. The existing main `solveLinear` remains available.

## Column-pivoted economy Householder QR

`pivotedQR(A,tol?)` returns Q m×k, R k×n, k=min(m,n).
Recompute trailing column norms at each step (avoid unstable norm
downdates), choose largest norm, earliest on exact stored ties,
swap the entire active columns including previously formed entries.
Column `permutation` maps the new column j to original p[j];
S[:,p]=Q R. The `pivots` list contains each chosen 0-based current
column position. For active x≠0, sign=+1 if x₀≥0 else −1,
alpha=−sign||x||, v=x/||x||+sign e₀, unit reflector u=v/||v||.
Apply H=I−2u uᵀ, write alpha and exact structural zeros below it.
Empty reflector is identity for zero trailing column. Diagonal signs
are not forced positive. The actual `reflectors` are returned in
step order. Apply them in reverse to the first k columns of I to
construct economy Q. Thus HᵀH=I exactly in mathematical arithmetic;
numerical `orthogonalityResidual`=||QᵀQ−I_k||_F and
`factorResidual`=||S[:,p]−QR||_F/||S||_F report measured finite
defects rather than assert exact orthogonality.

`leastSquaresQR(A,b,tol?)` requires m≥n and unambiguous full column
rank. Compute y=Qᵀ b_scaled, back substitute R z=y, unpermute
coefficients, rescale independently. Never forms AᵀA to solve.
`basisProjection` is an alias: coordinates in the original columns,
projection A x, and residual b−A x. With full column rank the minimiser
is unique, and the residual orthogonal to the column span in exact
arithmetic. Rank deficient, underdetermined and near-threshold systems
are rejected; choosing free variables zero is NOT generally minimum
norm. #105's SVD minimum-norm branch remains separate until explicit
integration. This branch does not claim to fill that separate acceptance
obligation yet.

Numerical cancellation: if a transformed RHS dot component is within
8*m*epsilon times its absolute product sum, set a cancellation-risk
flag. If the whole transformed RHS norm is also below
8*m*epsilon*||b_scaled||, reject as unresolved projected RHS
cancellation, even if exact orthogonality is possible. A zero RHS or
structurally zero dot products are still accepted. Triangular steps
also flag small differences relative to absolute term sums.
`cancellationRisk` is a heuristic warning, not a rigorous FP interval
and not a universal error detector; small individual coordinates may
have no relative accuracy even when residuals are good. For example,
a constant column and b=[10¹⁰⁰,1,1,−10¹⁰⁰] have exact fit coefficient
1/2, but plain QR can yield a spurious O(10⁸⁴) answer. This reference
rejects that projected-RHS cancellation rather than report it as
reliable. For exact orthogonal RHS with cancellation, a future exact
or multiprecision path may resolve the ambiguity.

## Residual and backward-error diagnostics

Return coefficients, projection, residual (all physical units), along
with residualNormScaled=||r/bscale||₂. Recompute projection and residual
from the rounded returned coefficients, in scaled coordinates to avoid
overflow; checked rescaling to physical units. Relative residual
=||r||₂/||b||₂ (zero for both zero, null if zero denominator/nonzero
residual); `normalizedResidual`=||r||₂/(||A||_F||x||₂+||b||₂),
same zero convention. For the direct LU equation solve this is returned
as `backwardError` and gated as above. For least squares it is only
an equation-consistency indicator, NOT a least-squares backward
error (the latter field is null). For A=[[1],[0]], b=[0,1], the exact
minimiser x=0 legitimately has normalizedResidual=1 and orthogonal
residual. QR additionally reports ||Qᵀr_scaled||₂/
||b_scaled||₂, zero for zero RHS. LU orthogonality field null.
A least-squares residual may legitimately be large. A small LU backward
error does not imply small forward coefficient error or small
absolute residual for ill-conditioned or nearly orthogonal systems.
No bound on numerical rank accuracy or a generic condition-number
estimate is claimed.

## Verification and proof scope

Independent [NumPy/SciPy/mpmath/SymPy reference](../symbolic/pivoted_factorizations.py)
uses LAPACK LU/column-pivoted QR, independent reconstruction and
orthogonality, actual pivot/reflector replay, NumPy SVD-based least
squares/square solve and 100-digit independently normalised solve
references, plus exact SymPy integer examples. Tests stress tall/wide,
singular, duplicate/zero columns, deterministic tie, exact/near rank
threshold, Hilbert/Vandermonde/noisy fits, scales 10⁺¹⁰⁰ and 10⁻¹⁰⁰
and independent matrix/RHS scales, cancellation/subnormals, zero RHS,
actual 128×128 cap, stored integer ties at ±2⁵³ and Wilkinson
growth rejection. For very ill-conditioned inputs coefficient
tolerance is condition-scaled and residual checks use appropriate
normwise scale, not blanket forward-error promises. Independent
reference initially exposed ordinary QR cancellation above and prompted
the conservative gate.

Scratch-only cross-check: exact immutable #101 head
b9f3d299f53ef4ef19eb93ce4bfd433f268a0770, #105 head
d33a31a1816f327e18ec6a62f22180bf313b3cf3, #119 head
596e64c5beccfd87e79071a559f894b00a15d729. Verified exact remote
source blob hashes (respectively 0688e6c806425635170b37c3b4528c87010b52bb,
d0ea0e4034627786a6310583a8fcd384002d0b8d,
b45fbff5afa8b0abb83f0c993c08bc2a0cb4f3bf). In a separate scratch import,
12 SPD integer LU examples agree with native solveLinear, exact RREF and
exact LDL, 12 full-rank LS examples agree with the SVD reference, and a
rank-deficient QR example rejects while SVD remains available. Not
production imports or stacked dependencies; explicit integration later.

Lean exact bounded indexed matrix/permutation, lower/upper factor
checkers, PA=LU and AP=QR/QᵀQ soundness under checker hypotheses,
row swaps/elimination/annihilation, triangular recurrence and
uniqueness, actual Householder action/involution/orthogonality and
annihilation under nonzero reflector/normalisation assumptions,
finite reflector composition and count, exact orthogonal projection
residual and Pythagorean objective/minimum/uniqueness under stated
positive definiteness and full-rank assumptions. Concrete exact
rational checker examples. These are exact algebraic certificates and
not a proof of floating-point factorization backward error, strong
rank-revealing pivoting or binary64 relative coordinate accuracy.
Wolfram source runner checks shared fixtures via ReportSucceeded;
runtime unavailable. Dense large batched dot/panel updates may be
suitable for measured SIMD/GPU in a separate factor/compute integration
(#77); these bounded sequential references do not claim acceleration.

### Executed validation

- Full repository: 72 Node tests, 35 Python tests, 30 Rust tests in
  each of the default and explicit 2021 editions, 1,151 Julia assertions
  (796 new: 751 fixture and 45 bounds/cancellation assertions).
- Independent NumPy/SciPy: 146 QR, 59 LU, 137 solve comparisons
  (27 independently computed at 100 digits), three exact SymPy
  examples; 163 portable fixtures. Maximum scaled factor defect
  1.027e-15 and Q orthogonality defect 3.994e-15; maximum observed
  coefficient discrepancy 1.052e-7 on ill-conditioned examples, not
  a generic accuracy bound. Wilkinson and cancellation refusal tested.
- All nine Lean files compile on Lean 4.36.0; all 44 new theorem
  axiom reports use only standard axioms (propext, Classical.choice,
  Quot.sound), no sorryAx. Wolfram runner/source delimiter checks only;
  no Wolfram execution or acceleration claim.
