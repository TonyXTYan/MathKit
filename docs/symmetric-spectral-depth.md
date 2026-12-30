# Finite symmetric eigenpairs and spectral references

Depth pass A2, bounded backend continuation of #16, #43, #73.
**Stacked on #137 exact 54a87a35149dcf000846ef476cc0841a1051acc9.**
Merge #137 first, retarget this draft to the reviewed integration base,
rerun whole-repo and independent review gates. No unmerged hidden import
and no production UI or Pages. #105 SVD/minimum norm, #115 CSR Krylov,
native linear maps and A1 LU/QR retain their separate APIs. General
non-normal eigenvectors, generalized eigenproblems, matrix exponential,
Arnoldi/Lanczos/QR iteration and spectral pollution of unbounded
operators remain open.

## API and domain

Same files and module as the finite ensembles:
[JS](../js/linear-algebra/random-matrices.js),
[Python](../python/random_matrices.py),
[Rust](../rust/random_matrices.rs),
[Julia](../julia/random_matrices.jl),
[Wolfram](../wolfram/RandomMatrices.wl).
JS camel case, Python/Rust/Julia snake case, WL Pascal case.
Square real binary64 matrix, 1…32 rows (realEigen2 exactly two).
JS/Python/Rust row lists, Julia matrix, WL nested list. Validate types,
finite magnitude ≤1e100, zero or ≥1e-200, then scale by maximum absolute
entry (one for zero matrix). Reject nonzero normalised input magnitude
<1e-100. Python and Julia round validated input to Float64 before
stored symmetry/tie tests; WL compares exact stored machine values.
Julia guards before arithmetic avoid typemin and unsigned overflow.
Symmetric operations require exact stored mirror entries; no silently
symmetrising a non-symmetric matrix.

## Real 2×2 classification

For A=[[a,b],[c,d]], characteristic polynomial
p(λ)=λ²−(a+d)λ+ad−bc, center m=(a+d)/2 and discriminant
δ=((a−d)/2)²+bc. Return kind and two [real,imaginary] values ordered
by increasing real root or negative then positive imaginary part.
Kinds: real (distinct), complex conjugate, scalar (A=λI), defective
(repeated nonscalar), unresolved (null values); discriminantScaled is
δ/scale². For triangular matrices b=0 or c=0 use exact stored diagonal
roots directly. For integer-valued binary64 entries |v|≤2²⁴, compute
(a−d)²+4bc and ad−bc exactly in binary64 before dividing by scale; these
integers are within 2⁵³. Exact rational theorem covers the characteristic
polynomial and division by the nonzero larger root.

For general entries use scaled arithmetic. Compute half-trace and
half-difference before scaling to preserve near cancelling original
diagonals, in particular the real part of a complex pair. With δ>0 use
the larger-magnitude m+sign(m)√δ, then determinant divided by that root,
not cancellation-prone m−√δ. Guard |δ|≤64 eps times sum of absolute
discriminant terms, and |det|≤64 eps times sum of absolute determinant
terms in noninteger branch; return unresolved and no invented
classification or near-zero root. Some exactly repeated or singular
noninteger cases deliberately return unresolved. Distinct roots
coinciding after physical rescaling also unresolved. This heuristic
is not a universal sign/interval or relative-root-error proof. General
nonnormal eigenvector/eigenspace computation is not claimed.

## Symmetric eigenpairs (shared cyclic kernel)

symmetricEigen returns sorted ascending physical eigenvalues, orthonormal
column eigenvectors (matrix Q), scale, sweep count, and each
||S q_j−λ_scaled,j q_j||₂; orthogonalityResidual=||QᵀQ−I||F.
S=A/scale. Refactor #137's actual cyclic Jacobi kernel so the ensemble
spectrum still calls the same rotations and returns values only; the
public eigenpair path accumulates rotations into Q=I, then sorts its
columns with the values. Stable t=2b/(d+sign(d)hypot(d,2b)), sign(0)=+,
c=1/sqrt(1+t²), s=t c. Original stop max upper off-diagonal ≤2e−15 in
scaled coordinates, maximum 80 full sweeps. Fail if not converged or
recomputed Frobenius residual/orthogonality defects exceed 64 n eps.
These conservative numerical checks do not prove general Jacobi
convergence or a componentwise floating-point bound. Near-zero roots
may have inaccurate relative values; close/repeated subspaces may have
arbitrary orthonormal basis orientation. Wolfram uses the existing
vendor scaled Eigensystem approach (sweep count null), no claim of
same iteration or runtime validation. Compare subspaces, not vector
signs or bases in degenerate spaces.

## Projector and resolvent

spectralProjector(A,lo,hi): real open interval, strict lo<hi after
binary64 conversion, boundaries in same finite scalar domain. Reject
if any scaled eigenvalue is within 64 n eps of either boundary.
Compute P=sum(q_j q_jᵀ) for selected roots, report rank, 0-based
indices and marginScaled. Cluster selections are invariant under exact
orthogonal basis changes within the cluster; a range that splits a
near-degenerate cluster is intentionally rejected at an unresolved
boundary. For a proper nonempty subspace also compute gapScaled, the smallest
selected/excluded spectral separation, and sensitivity =
(||eigenpair residuals||₂ + 8 n eps)/gapScaled. Refuse sensitivity
greater than 1e−6 (including nonfinite values): edge clearance alone
is insufficient to resolve eigenvectors. This is a conservative
residual/gap heuristic inspired by the conditional spectral residual
bound, not a formal FP enclosure or rigorous Davis–Kahan bound.
Example A=[[1,2e−15],[2e−15,1+1e−13]] and interval cutting between its
two roots: the Jacobi stop alone can return a diagonal projector
where the exact offdiagonal is about −0.02. Refuse the split.
A whole cluster separated from other roots is accepted; valid empty
and full selection returns exact 0 and I, with gap null and
sensitivity zero.

symmetricResolvent(A,z): real shift, convention R=(A−zI)⁻¹,
not (zI−A)⁻¹. Same scalar guard, reject if minimum scaled spectral
distance ≤64 n eps. Compute
R=(1/scale) Q diag[1/(λ_scaled−z/scale)] Qᵀ and recompute
|| (S−(z/scale)I)(scale R)−I ||F; fail if nonfinite or >1e−8.
The reported distanceScaled is in scaled coordinates.
This is an absolute residual gate; no guarantee of accurate tiny
components or forward error when ill-conditioned. There is no blanket
normal/non-normal resolvent or unbounded domain claim. Neumaier dot
products in these references still round individual products, and
subnormal derived components can be unresolved. Scalar references
remain sequential; meaningful accelerated batched kernels require
their own measured evidence, no GPU or SIMD performance claim here.

## Mathematical evidence

Lean exact finite eigenCheck, projectorCheck, resolventCheck loop
over bounded indices and certify symmetry, eigenpair equations,
both orthogonal-basis identities, self-adjoint/idempotent/commuting
projector, and both resolvent inverse equations. Weighted finite
spectral sum and basis action under orthonormality; exact resolvent
eigenaction, characteristic polynomial/paired roots/nonzero-root
division, Jacobi trace/determinant/annihilation under stated rotation
hypotheses, finite coefficient residual identity and squared gap
bound over rationals (requires the orthonormal expansion hypothesis to
relate coefficients to vector norm; no arbitrary operator theorem).
Concrete exact rational checker examples. Candidate pair count
2*pairs(n)+n=n², 32 rows and 80 sweeps cap 39,680 candidate rotations,
not a numerical convergence theorem or operation timing bound.

Independent [oracle](../symbolic/symmetric_spectral_depth.py) compares
mpmath 140-digit exact-stored-input roots, NumPy LAPACK eigh,
projectors and matrix inverse, SymPy exact characteristic/projector/
inverse identities. Tests include integer defective and rotations,
near-cancelled discriminants/determinants, complex trace cancellation,
repeated cluster, shifted singularity, 1e±98 scales, dynamic diagonals,
full 32×32 cap and invalid inputs. The 242 portable small fixtures plus
separate deterministic 32×32 tests run in every available port;
independent oracle also tests random 10,16,32 row matrices. Retain
existing #137 fixture suite, which validates backward compatible
ensemble spectra. WL runner uses ReportSucceeded and validated fixture
tokens, but no local WL runtime. Independent fixture verification is read-only
by default; use the explicit --write option only for regeneration.

### Executed validation

On the exact code checkpoint ba5c4013380e28c0d9a6260ed047028828ff64ac:
full stacked repository 74 Node tests, 37 Python tests, 32 Rust tests
in each default and explicit 2021 edition, 1,853 Julia assertions
(560 new: 529 fixture, 31 cap/guard assertions; 938 retained ensemble
assertions). All nine Lean files compile with Lean 4.36.0; all 35 new
theorem axiom reports use only standard propext, Classical.choice and
Quot.sound, no sorryAx. Independent mpmath/NumPy comparisons: 140 2×2
root cases, 57 symmetric eigensystems, 39 projectors and 42 resolvents;
242 shared fixtures; max scaled 2×2 root discrepancy 3.740e−16, max
eigenpair/orthogonality defect 4.558e−14, max resolvent residual
4.973e−14 on tested cases, not universal bounds. Three exact SymPy
characteristic examples and exact projector/inverse identity; tiny-gap
projector split reference offdiagonal −0.019999979168329117823 refused,
whole cluster accepted. Retained ensemble oracle: 245 independent NumPy
cases, 185 portable fixtures; max scaled eigen discrepancy 1.066e−14.
Wolfram source delimiters and fail-exit runner inspected, not executed.
No accelerator or floating-point proof claim.
