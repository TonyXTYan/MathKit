# Small SVD, PCA and least squares

Partial numerical backend for #25 (PCA and SVD) and #26 (least squares and
gradient descent), shared with geometrical linear-map work. It does not
replace the existing [dense square solver](implicit.md) or rely on a separate
exact row-elimination implementation. This is a bounded deterministic
reference for small tall/square real matrices, not a general large-scale
linear algebra package.

## Domain and numerical rank

Input matrices use rows of samples, 1≤m≤128 rows and 1≤n≤8 columns, with
m≥n; ragged/empty/wide matrices and nonfinite values are rejected.
Components of public inputs have magnitude ≤10¹⁰⁰. A nonzero matrix
scale max|A_ij| below 10⁻¹⁰⁰ is rejected (also for the internally centred
PCA matrix and the gradient design), avoiding extreme-scale underflow in
singular values and squared moments. Exactly zero matrices are valid.
Computed coefficients may exceed the public input bound; later calls
can reject them. Arithmetic is checked for nonfinite results, not
guaranteed accurate for all finite inputs. Relative rank tolerance is
in [10⁻¹²,10⁻²], default 10⁻¹²; singular modes with
σ_i > rankTolerance × σ_max are retained. This is a numerical rank
definition, not an exact rank certificate or a statistical noise cutoff.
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
in Frobenius norm, and maximum measured `orthogonalityError` across
both factors. No left orthonormal completion of discarded zero modes
is returned.

`truncatedSvd(A,k,rankTolerance)` reconstructs
Σ_{i<min(k,rank)} σ_i u_i v_iᵀ, k∈[0,n]. Reports actual residual and
relative residual plus ideal `tailEnergy` = Σ discarded σ_i², spectrum,
rank and `componentsUsed`. The exact SVD identity gives optimal
Frobenius rank-k approximation; these finite-precision factors are
approximate, especially at a rank gap close to tolerance. Repeated
singular values permit equally optimal different reconstructions when
k cuts through a degenerate block.

## Centered PCA

`principalComponents(samples,k,rankTolerance)` requires at least two
rows. Center using first-row reference offsets: average (x−reference),
then center by (x−reference)−meanDelta. The reported mean is reference+
meanDelta; it may round when offset variations are tiny relative to
absolute magnitude. The sample covariance is centered XᵀX/(m−1)
(computed directly; **not** used to find the singular vectors).
PCA uses the same SVD of centered X, full right components V,
variance σ²/(m−1), explained-variance ratios, retained scores
X V_k and reconstruction mean + score V_kᵀ. `residualNorm` measures
centered-space reconstruction error, not mean-rounding loss on large
absolute offsets. Zero variance is an explicit flag; all explained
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
`normalResidual`=Aᵀ residual, rank and spectrum. It is minimum-norm
least squares **in the retained numerical subspace**; if that is the
complete nonzero singular subspace, it gives the usual Moore–Penrose
solution (rank-deficient matrices supported). Deliberately discarded
nonzero modes change the optimisation problem and the full normal
residual may not vanish. For an intercept, explicitly include a ones
column in A; no intercept is inserted or penalised.

`leastSquaresStep(A,b,beta,learningRate)` uses
L(β)=||Aβ−b||²/(2m), gradient g=Aᵀ(Aβ−b)/m,
β_next=β−ηg. Takes one checked, finite step at any nonnegative finite η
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
increases loss. This does not establish general machine convergence.

[Lean](../lean/SVD.lean) proves actual exact Jacobi pair rotation, Gram
moments and energy, algebraic root/cross annihilation, row action
preserving B=A V, orthonormal coefficient recovery and energy,
projection residual/minimization, retained pseudoinverse row action and
minimum norm under orthogonal-null perturbations, exact Frobenius tail
energy with certified orthonormal singular factors and sorted-mode
selection within the supplied orthogonal modes, exact centering,
normal-gradient finite-sum identity, Cauchy/Frobenius curvature bound and
conditional safe gradient descent, and finite geometric eigenmode
error/contraction factor. These are exact algebraic and conditional
certificates, not the complete general Eckart–Young proof for arbitrary
rank-k matrices, floating Jacobi sweep convergence/stability, exact
rank determination or machine error proof.

The small bounded reference uses scalar CPU loops. A local informational
Node 24.24.0 measurement on x86_64 AMD EPYC 9V74 (seven measurements after
one warm-up of deterministic dense data) gave median 1.229 ms for 16×8
and 2.732 ms for 128×8, both six changed sweeps. Larger image/PCA/least
squares batches are suitable SIMD/GPU/blocked linear algebra workloads,
but no new accelerated path or speedup claim is made here. General
wide/large matrices, image compression, arbitrary exact best-rank proof,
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

Full local suites passed: Node 73, Python 36, Rust 31, Julia 853 assertions.
All nine Lean modules compiled; all 48 new theorem axiom checks used only
standard Lean axioms and no sorryAx. Wolfram source and test runner received
only a delimiter inspection, not execution.
