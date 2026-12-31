# Small SVD, PCA and least squares

Partial numerical backend for #25 (PCA and SVD) and #26 (least squares and
gradient descent), shared with geometrical linear-map work. It does not
replace the existing [dense square solver](implicit.md) or rely on a separate
exact row-elimination implementation. This is a bounded deterministic
reference for small tall/square real matrices, not a general large-scale
linear algebra package.

## Domain and numerical rank

Input matrices use rows of samples, 1≤m≤128 rows and 1≤n≤8 columns, with
m≥n; ragged/empty/wide matrices and nonfinite values are rejected by these original APIs. For the separate economy wide/tall and standardized PCA APIs see [A3 depth](wide-svd-pca-depth.md).
Components of public inputs have magnitude ≤10¹⁰⁰. A nonzero matrix
scale max|A_ij| below 10⁻¹⁰⁰ is rejected (also for the internally centred
PCA matrix and the gradient design), avoiding extreme-scale underflow in
singular values and squared moments. Exactly zero matrices are valid.
Computed coefficients may exceed the public input bound; later calls
can reject them. Arithmetic is checked for nonfinite results, not
guaranteed accurate for all finite inputs. Relative rank tolerance is
in [10⁻¹²,10⁻²], default 10⁻¹²; singular modes with
σ_i > rankTolerance × σ_max are retained. This is a numerical rank
definition, not an exact rank certificate or a statistical noise cutoff. The Wolfram port uses exact stored binary representations for discrete input magnitude/scale, rank-tolerance, retained-rank and safe-step comparisons (the rank threshold is the computed rounded threshold). Adjacent machine-value source fixtures distinguish equality from one-bit steps, without changing Jacobi orthogonality or residual tolerances.
Ill-conditioned retained solutions can have large coefficient error
even when residual is small.

## One-sided Jacobi SVD

`smallSvd(A,rankTolerance)` scales the design by its maximum absolute
entry, then applies pairwise Jacobi rotations directly to its columns
B=A/scale and the right factor V initially identity. For column pair
p,q, α=⟨B_p,B_p⟩, β=⟨B_q,B_q⟩, γ=⟨B_p,B_q⟩; set τ=(β−α)/(2γ),
t=sign(τ)/(abs(τ)+hypot(1,τ)) (positive sign for zero), c=1/hypot(1,t),
s=c t. Rotate each pair to c B_p−s B_q, s B_p+c B_q and apply the
same operation to V, preserving B=A V/scale in exact arithmetic.
This avoids solving eigenvectors or least squares through the squared
condition number of a normal-equation system. Dot sums use compensated
summation.

The orthogonality tolerance is 10⁻¹⁴ relative to the product of column
norms, **separate from the rank cutoff**. Columns below 10⁻¹⁴ times the
normalised Frobenius norm are ignored during rotations; they cannot
meet the minimum supported relative rank threshold. At most 64
cyclic sweeps are attempted; if no rotation-free sweep is found, throw
rather than claim convergence. No universal convergence rate or
backward-stability guarantee for this finite-precision implementation
is asserted. Singular values are column norms after rotations,
rescaled and sorted descending (including discarded small modes).
Discarded column norms and their tail energy are resolution-limited estimates, not certified small singular values; ignored columns may remain nonorthogonal or underflow during scaling. The rank cutoff is unaffected.
The sign of each right vector is fixed using its largest-magnitude
coordinate, with the corresponding left vector sign matched; repeated
or very close singular values define a subspace, not unique individual
vectors. Near-tie order/sign can vary across floating implementations.

Returns `singularValues` (all n), `rank`, absolute `rankThreshold`,
`conditionEstimate` = σ_max/σ_smallest retained (null at rank zero,
not the condition of a rank-deficient full matrix), `left` (m×rank
retained orthonormal columns), `right` (n×n full right basis),
`sweeps` (number of sweeps in which rotations were required),
`residualNorm` and `relativeResidual` for actual retained reconstruction
in Frobenius norm evaluated in original input units (the relative residual can still underflow), and maximum measured `orthogonalityError` across
both factors. No left orthonormal completion of discarded zero modes
is returned.

`truncatedSvd(A,k,rankTolerance)` reconstructs
Σ_{i<min(k,rank)} σ_i u_i v_iᵀ, k∈[0,n]. Reports actual residual and
relative residual plus ideal `tailEnergy` = Σ discarded σ_i², spectrum,
rank and `componentsUsed`. Discarded norms can be unresolved, so tail energy is an estimate and may underflow; use the actual residual for attained approximation error. The exact SVD identity gives optimal
Frobenius rank-k approximation; these finite-precision factors are
approximate, especially at a rank gap close to tolerance. Repeated
singular values permit equally optimal different reconstructions when
k cuts through a degenerate block.

## Centered PCA

`principalComponents(samples,k,rankTolerance)` requires at least two
rows. For each feature use a first-row anchor only when all its entries
have the same sign and lie within a factor of two (exact subtraction by
Sterbenz's lemma); otherwise use zero. Sum offsets with error-free
TwoSum expansions before dividing by m, then center by
(offset−meanDelta). The reported mean is anchor+meanDelta and may round
at large absolute offsets. Evaluate sample covariance using the exact
offset-coordinate identity
`(m Σ offset_j offset_k − (Σ offset_j)(Σ offset_k))/(m(m−1))`
with expanded products and sums; this preserves cross-feature covariance
through cancellation and is **not** used to find singular vectors.
PCA uses the same SVD of centered X, full right components V,
variance σ²/(m−1), explained-variance ratios, retained scores
X V_k and reconstruction by summing anchor, meanDelta and projection
together, rather than restoring only the rounded mean. If all n directions
are retained, the full orthonormal projection is the identity; return the
original samples directly (avoids gratuitous rounding). `residualNorm`
still measures the computed centered-space projection error, not a bound
on the error of a rounded mean or an exact floating-point certificate. Zero variance is an explicit flag; all explained
ratios are conventionally zero in that case, since the fractions are
mathematically undefined. Standardisation/feature rescaling is not
performed automatically. A requested k above rank uses only retained
components.

```js
import { smallSvd, truncatedSvd, principalComponents } from '@tonyxtyan/mathkit/linear-algebra';
smallSvd([[1,2],[2,4],[3,6]]); // rank 1, sigma=[sqrt(70),0] approximately
truncatedSvd([[3,0],[0,1]],1); // rank-1 reconstruction, residual norm 1
principalComponents([[1,2],[2,3],[3,4]],1); // mean [2,3], sample covariance all ones
```

## Regression and gradient steps

`leastSquaresFit(A,b,rankTolerance)` uses the same retained singular
subspace: β=Σ_{i<rank} v_i (u_iᵀb)/σ_i. No normal-equation solve. Returns
coefficients, fitted=Aβ, residual=b−fitted, its norm,
`normalResidual`=Aᵀ(b−Aβ) for the returned coefficients, accumulated from
the expanded residual before rounding the individual public residual
entries, rank and spectrum. It is minimum-norm
least squares **in the retained numerical subspace**; if that is the
complete nonzero singular subspace, it gives the usual Moore–Penrose
solution (rank-deficient matrices supported). Deliberately discarded
nonzero modes change the optimisation problem and the full normal
residual may not vanish. For an intercept, explicitly include a ones
column in A; no intercept is inserted or penalised.

`leastSquaresStep(A,b,beta,learningRate)` uses
L(β)=||Aβ−b||²/(2m), gradient g=Aᵀ(Aβ−b)/m,
β_next=β−ηg. Preserve low components of Aβ−b while computing the normal
gradient, and combine the update using compensated products. Takes one
checked, finite step at any nonnegative finite η
to support exploration of instability (not a guarantee of descent).
Returns gradient, next, loss, nextLoss, `safeMaxRate`=m/||A||_F²
(conservative reciprocal curvature bound; null if A=0), and
`safeStep` indicating η≤safeMaxRate. This bound guarantees nonincrease
in exact arithmetic; floating evaluation can round small improvements.
An unsafe rate is not automatically unstable; actual stability depends
on spectrum and direction. Near a fixed optimum, eigenmode error
multiplies by 1−ηλ where λ is the eigenvalue of AᵀA/m, with contraction
for 0<ηλ<2. Nullspace coordinates are unchanged. No full nonlinear
optimiser, uncertainty estimate or regularisation is included.

Critical regression projections, covariance, scores and gradient updates
use nonoverlapping TwoSum expansions and error-free products (Dekker in
JS/Python, fused multiply-add residual in Rust/Julia; Wolfram uses exact
stored-number rational arithmetic). Ordinary scaled Jacobi sums use
Neumaier compensation. Cancellation-sensitive nonzero products below
2⁻⁹⁶⁸ are conservatively rejected in the expansion paths, rather than
silently lose their low bits or underflow before cancellation. Overflow
also rejects. This is a deliberate domain limit, not a guarantee of
correct rounding for every output; computed singular vectors, rounded
centered coordinates, division and subspace conditioning remain
finite-precision approximations. For example an approximately known
singular vector itself can make an extremely cancelling projection
uncertain. Losses use rounded residual values; tiny exact loss changes
may be invisible at the absolute magnitude of the loss.

```js
import { leastSquaresFit, leastSquaresStep } from '@tonyxtyan/mathkit/linear-algebra';
const A=[[1,1],[1,2],[1,3]], b=[3,5,7];
leastSquaresFit(A,b); // coefficients approximately [1,2]
leastSquaresStep(A,b,[0,0],.1); // checked step, lower loss
```

Python/Rust/Julia snake_case APIs are in `python/svd.py`,
`rust/svd.rs`, `julia/svd.jl`. Rust has explicit tolerance/component
parameters, snake_case result fields, and Option values for zero rank/
curvature. Julia matrices (including zero-column shape) are native
matrices; other ports use rows as arrays/lists. Optional Wolfram Language
`wolfram/SVD.wl` uses SmallSVD, TruncatedSVD, **SmallPrincipalComponents**
(to avoid a built-in name conflict), LeastSquaresFit and LeastSquaresStep.

## Evidence and limits

[Independent references](../symbolic/svd.py) use NumPy's LAPACK SVD rather
than the tested Jacobi iteration, and SymPy exact integer rank/pseudoinverse,
two-column eigenvalue spectra, exact binary-input centering/covariance and
mean-square gradient calculations. 58 deterministic reference cases include
zero, repeated values, rank deficiency (including 12×8 rank three),
near-singular and cutoff modes, tiny/large scales, centred constant rows,
large representable offsets, random small and 128×8 matrices, analytic line
fit, and safe/unsafe gradient steps. The four executed ports check spectra,
rank, fit, covariance, variance and residual fields; additionally check
orthogonality, A V=U σ on retained modes, actual reconstruction residual,
covariance eigenpair relation, variance trace and orthogonality to discarded
right directions. Tests compare invariants rather than arbitrary repeated
eigenvectors. Main tolerance is 5×10⁻⁹ times max(|reference|, appropriate
matrix/data scale,10⁻³⁰⁰); tighter orthogonality/reconstruction and tiny
known diagonal-mode checks are included. A 1000-step regression reaches
the analytic line solution with monotone safe-rate loss; one large rate
increases loss. This does not establish general machine convergence. Strict corrective
regressions additionally exercise all six permutations of
[10¹⁰⁰, 1, −10¹⁰⁰], the 1/3 intercept and gradient, a residual whose small
parts are lost by naive subtraction, a 2⁻⁵⁵ gradient from rounded-product
cancellation, PCA mean and mixed covariance 1/3, full-rank exact sample
restoration, [10¹⁶, 10¹⁶+2] and an original-scale 10⁻³⁰⁰ residual.
Independent exact SymPy rational checks establish these reference values.

[Lean](../lean/SVD.lean) proves actual exact Jacobi pair rotation, Gram
moments and energy, algebraic root/cross annihilation, row action
preserving B=A V, orthonormal coefficient recovery and energy,
projection residual/minimization, retained pseudoinverse row action and
minimum norm under orthogonal-null perturbations, exact Frobenius tail
energy with certified orthonormal singular factors and sorted-mode
selection within the supplied orthogonal modes, exact centering,
normal-gradient finite-sum identity, Cauchy/Frobenius curvature bound and
conditional safe gradient descent, and finite geometric eigenmode
error/contraction factor. Three exact algebraic additions certify the
centered cross expansion, covariance numerator, and split residual
gradient; no claim of a verified floating expansion implementation. These are exact algebraic and conditional
certificates, not the complete general Eckart–Young proof for arbitrary
rank-k matrices, floating Jacobi sweep convergence/stability, exact
rank determination or machine error proof.

The small bounded reference uses scalar CPU loops. A local informational
Node 24.24.0 measurement on x86_64 AMD EPYC 9V74 (seven measurements after
one warm-up of deterministic dense trigonometric data, corrected scalar
implementation) gave median 0.868 ms for 16×8 (five changed sweeps)
and 2.294 ms for 128×8 (six sweeps). This is not a controlled before/after
speed comparison. Larger image/PCA/least
squares batches are suitable SIMD/GPU/blocked linear algebra workloads,
but no new accelerated path or speedup claim is made here. General
larger matrices beyond the separate bounded [A3 depth](wide-svd-pca-depth.md), full real-image deployment, arbitrary exact best-rank proof,
standalone QR/factorisation, user feature standardisation, pooling/
regularisation, optimiser and UI remain subsequent stages. No Pages changes.

## Reproduce

```sh
npm test
python3 -m unittest discover -s tests -p 'test_*.py'
python3 symbolic/svd.py  # optional independent NumPy/SymPy reference check
rustc --test rust/svd.rs -o /tmp/mathkit-svd && /tmp/mathkit-svd
julia --startup-file=no tests/svd.jl
lean lean/SVD.lean
# Optional licensed runtime:
wolframscript -file tests/svd.wl
```

Local Node 24.24.0, Python 3.12.16/NumPy 2.3.5/SymPy 1.14.0, Rust
1.101.0, Julia 1.11.7 and Lean 4.36.0 (existing mathematical-physics pin).
NumPy is optional for independent reference regeneration, not an implementation
dependency. Wolfram port and tests supplied but unrun because runtime unavailable.
No dependency pins or build architecture changed.

Full corrected local suites passed: Node 74, Python 37, Rust 32, Julia
911 assertions; all nine Lean modules compiled. All 51 SVD theorem axiom
checks (48 original plus three exact identities) use only standard Lean
axioms/no sorryAx. Additional independent 200 exact-rational gradient
checks covered two executable ports (JS/Python), maximum relative error
2.23×10⁻¹⁶; 240 LAPACK SVD/least-squares cases matched retained rank, with
worst normalized singular error 2.02×10⁻¹⁴ and retained condition-dependent
coefficient relative error 5.01×10⁻⁶. Wolfram remains unexecuted. Wolfram source and test runner received
only a delimiter inspection, not execution.
