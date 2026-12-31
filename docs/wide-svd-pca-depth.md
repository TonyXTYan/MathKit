# Wide economy SVD, rank-k reconstruction and PCA

Depth pass A3 for #25 and #16 (bounded reusable numerical backend).
**Stacked on #105 exact d33a31a1816f327e18ec6a62f22180bf313b3cf3.**
Merge #105 first, then retarget this draft and repeat full integration
and independent validation. No automatic promotion, production UI or
Pages. #142 LU/QR and #143 spectral work remain separate; no unmerged
imports. Existing tall smallSvd/truncatedSvd, principalComponents
and retained-rank leastSquaresFit retain their old contracts.

## API and shapes

[JavaScript](../js/linear-algebra/svd.js),
[Python](../python/svd.py), [Rust](../rust/svd.rs),
[Julia](../julia/svd.jl), [Wolfram](../wolfram/SVD.wl).
New economySvd(A,rankTolerance), truncatedEconomySvd(A,k,rankTolerance),
economyPca(samples,k,standardize=false,rankTolerance). Python/Rust/Julia
snake-case, Wolfram Pascal-case. Rust explicit arguments and nested
TailDiagnostics struct; other ports flat diagnostic keys. JS row
lists/Float64Array rows, Python/Rust row lists, Julia matrix, WL list.

Both dimensions 1…128, smaller dimension p=min(m,n)≤16. Values finite
binary64, |value|≤1e100. Nonzero external entry ≥1e-200 and ≥1e-100
relative to matrix max magnitude; reject unresolved input scale.
Original Jacobi kernel still requires its nonzero global input scale
≥1e-100 (standardized PCA may satisfy that despite tiny original
values). Python and Julia validate before conversion to binary64;
Julia accepts integer and floating types, excluding Boolean, with
safe signed/unsigned input and k bounds before arithmetic. Wolfram
source compares exact stored binary64 and validates real/integer type;
runtime unavailable. Reuse original compensated scalar dot and
cancellation-sensitive expansion, including product under-resolution
refusal. Extremely disparate centered/standardized components or
arithmetic below representable thresholds may be rejected. No promise
of relative accuracy of tiny singular values or residual components.

## Shared one-sided Jacobi and economy completion

For m≥n call #105's one-sided Jacobi decompose(A,rt). For m<n use
decompose(Aᵀ,rt) exactly once, and exchange left/right factors because
Aᵀ=VΣUᵀ. Same original scaled rotations, 64-sweep failure bound, rank
tolerance [1e-12,1e-2] default1e-12, rank selected by strictly greater
than tolerance*largest singular value. Do not form AᵀA or duplicate
a Jacobi solver.

Return left=U m×p and right=V n×p, both economy orthonormal columns.
The old solver supplies retained left modes and complete right basis.
Complete the missing discarded-side columns by deterministic two-pass
modified Gram–Schmidt: project each coordinate unit vector away from
current columns, take the largest remaining norm (earliest exact tie),
normalize, repeat until p columns. Reject norm<1e-8 or measured max
Gram-entry defect>1e-10. Retained columns preserve pairing; zero or
numerically discarded modes have arbitrary orthogonal complement
orientation, **not claimed as an exact nullspace basis for tiny
nonzero dropped singular values**. Economy basis is not the full
ambient nullspace of a wide or tall matrix. Sign and degenerate
basis orientation are not unique.

Return singularValues (original computed spectrum) and
effectiveSingularValues (discarded modes set exactly zero), rank,
rankThreshold, rankAmbiguous if any value is within a factor of two
of threshold, sweeps, retained reconstruction residual, transposed,
orthogonalityError and basisAmbiguous (discarded mode or adjacent
singular gap ≤64 max(m,n) eps σmax). Diagnostic flags are practical
numerical cues, not an exact-rank, relative error or vector-gap
theorem. For repeated/nearly equal values different bases may be
equivalent; compare subspaces, not individual signed vectors.

## Rank-k reconstruction

Request k from 0…p. Reconstruct using used=min(k,numerical rank)
retained factors, report matrix and spectrum, rankAmbiguous,
selectionAmbiguous when a proper rank cut has the adjacent gap below
the above numerical floor. A repeated cut is intentionally not
promised to be unique; unlike projector selection, a rank-k
approximation can have valid objective error with arbitrary choice
within a degenerate subspace. No reliable individual vector orientation
or subspace accuracy claim in that case.

Compute measured ||A−UΣ_used Vᵀ||F and relative residual using
original source Frobenius energy. Estimated tailEnergy is the sum of
squared computed singular values beyond used; tailEnergyScaled and
residualEnergyScaled express these in max-entry scaled coordinates.
energyDiscrepancy = |residualEnergyScaled−tailEnergyScaled|/
||A/scale||F² (zero for zero matrix), reject >1e-10 as unresolved.
This is a conservative aggregate diagnostic, not a guarantee on
relative accuracy of an arbitrarily small tail or a rigorous FP
error interval. TailEnergy may underflow where the scaled diagnostic
is still meaningful. Synthetic image-like 16×64 rank-three matrix
reconstruction demonstrates compression concept without importing
an image dataset or claiming real compression speed.

## Centered and standardized PCA

Each row is a sample and columns are features; m≥2, p=min(m,n).
Use #105 anchor offsets (comparable same-sign differences are exact
by Sterbenz) and expansion sums for mean. Center every column. For
standardize=True compute sample standard deviation from scaled-hypot
centered norm divided by √(m−1), and analyze centered values divided
by that feature's standard deviation. Constant columns detected from
stored sample equality before centering: standardDeviation=0,
constantColumns flag, analyzed column exactly zero, effective divisor
one and original mean restored at reconstruction. This works even
when every column is constant: zero variance and zero ratios, rank0,
empty scores, mean reconstruction. Nonconstant zero standard
deviation is rejected, not treated as a constant. Standardization
is explicitly Boolean; no silent truthiness.

Compute covariance of analyzed data (centered covariance with offset
formula for unstandardized; standardized sample correlation using the
standardized coordinates and exact-product/expansion numerator).
Each nonconstant standardized covariance diagonal is approximately
one, each constant diagonal exactly zero. Eigenvalues of covariance
are σ²/(m−1); return p explainedVariance entries only (wide feature
space has n−p omitted zero covariance modes in exact arithmetic).
Variance ratios computed in scaled coordinates; use U/V from the same
economy SVD. Scores = Y V_used, projected Y = scores V_usedᵀ.
Undo scaling and anchoring for original-unit reconstructed data.
Report analyzed-coordinate residual/energy diagnostics and
originalResidualNorm measured from rounded physical-unit
reconstruction separately. Large-offset physical reconstruction
can lose differences below machine spacing; use analyzed residual
to compare retained PCA variance. Centered covariance may be
unresolved for extremely tiny absolute data; standardized pipeline
can handle examples at 1e-160 because analysis rescales them.
Mixed-scale cancellation and minimum kernel scale still guarded.

## Formal evidence and independent reference

Existing #105 Lean SVD proves Jacobi rotation/orthonormal projection,
Frobenius tail and optimal sorted prefix among supplied orthogonal
modes. New economyCheck validates exact dimensions, both orthonormal
bases and full synthesis; economySpectralCheck additionally certifies
ordered nonnegative exact rational singular values. Its soundness feeds certified Frobenius
tail, transpose synthesis and transpose norm/residual identities.
Zero-weight discarded directions do not affect synthesis. Exact
projection-completion normalization and orthogonality under stated
hypotheses; sample-standard-deviation energy identity and constant
branch. Conditional weighted capture inequality for any supplied
spectral energy weights in [0,1] with total ≤k and ordered energies
straddling a threshold proves upper bound on retained energy; with
a valid competitor's weights and energy correspondence this bounds
the optimum. It is NOT proof that every arbitrary matrix competitor
automatically has those hypotheses or a general Eckart–Young theorem.
Exact rational wide example with residual squared4. Candidate-pair
count 2*pairs(n)+n=n², 16 smaller dimension and 64 sweeps give
at most 7,680 candidate rotations; completion performs at most
16 additional columns under its progress checks. No FP proof or
unconditional Jacobi convergence claim.

Independent [oracle](../symbolic/wide_svd_pca_depth.py) uses NumPy
LAPACK SVD, mpmath 120-digit exact-stored-input singular values and
sample means/covariances, SymPy exact transpose/tail/covariance
witnesses. Stress wide/tall 16×128, repeated and zero modes, rank
threshold, small singular values, scale 1e±98/1e±100 where valid,
large-offset centered samples, standardized constant columns,
synthetic image-like rank-three matrices. Preserve all original #105
fixtures. New fixtures read-only verification by default; explicit
--write required to regenerate. New Wolfram runner uses validated
numeric tokens and ReportSucceeded fail exit; source-only.
No SIMD/GPU performance claim for these bounded reference kernels;
native Rust/Julia fused product residual is not SIMD evidence.
Large batched/tiled matrix acceleration requires separate executed
benchmark and parity tests.

### Executed validation

Code checkpoint c4391bb993c4b320124fcf8a1cc5ca137309ac5c:
complete stacked repository 76 Node tests, 39 Python tests, 34 Rust
tests in each default and explicit 2021 edition, 1,923 Julia
assertions (1,012 new: 973 fixture and 39 cap/guard; 556 retained
#105). Original 58 NumPy/SymPy fixtures and adverse exact examples
still pass; original fixture and Wolfram runner source blobs unchanged.
Independent A3 oracle: 60 SVD cases (49 at 120-digit mpmath reference),
48 PCA, 93 portable fixtures; max observed scaled singular difference
4.7803e-14, residual reconstruction correspondence difference
2.5751e-16, orthogonality defect 2.8243e-14, scaled tail norm
difference 4.9412e-14, normalized covariance discrepancy 4.441e-16.
Tested these cases, not a general FP bound. All nine stacked Lean
files compile on Lean 4.36.0; 23 new theorem axiom reports standard
propext, Classical.choice and Quot.sound only, no sorryAx. WL source
delimiters and ReportSucceeded runner checked, not executed. No
accelerator/large real-image production claim.
