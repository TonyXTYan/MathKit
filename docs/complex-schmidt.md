# Complex bipartite Schmidt decomposition and truncation

Partial backend #63/#84, distinct from #121's real exact tensors and #105's
real numerical SVD. No dependency on those unmerged branches; no UI, Pages or
full tensor-network simulator. At future aggregate integration union the
linear-algebra barrel and subject-map entry with other drafts.

## Input, convention and outputs

Input is a nonzero 2×N matrix of pairs [real, imaginary], N=1..8, each
component an integer −16..16. Python/JS/Rust/WL use two rows of pairs;
Julia uses a 2×N matrix of tuples or pairs, validating scalar type and range
before conversion (no Bool, overflow or narrowing). Outputs zero-based where
applicable; left/right arrays indexed by mode, rank-one and full reconstruction
matrices by state index. Signed machine zeros denote zero. Numeric arbitrary
complex amplitudes and general SVD are not supported in this exact-reference path.
Reject malformed shapes, sparse JS holes, zero states, out-of-range values.
A failed numerical certificate refuses rather than returning unsupported factors.

Treat the original amplitude matrix A as a bipartite state, normalized by
sqrt(t), t=Σ|Aij|². Gram A = A A†; Gram B = Aᵀ conj(A), the *physical* reduced
B numerator, not A†A (the latter is its complex conjugate).
Return exact integer complex numerator matrices and t, not falsely rounded
density entries; divide by t for normalized reductions. Both traces are t.
With [[a,z],[conj(z),d]] for Gram A, exact determinant D=ad−|z|² equals
sum_{j<k}|A0j A1k−A0k A1j|². Rank is 1 iff D=0, otherwise 2.
Verify area-minor certificate, equal trace and equal trace-square purity
on both reductions; purity rational string (t²−2D)/t². With components ≤16,
t≤8192, each complex Gram and minor product and all sums/determinants
are exactly representable in signed 64-bit and binary64 integer arithmetic
(all intermediates are bounded below 2^53). No arbitrary precision claim.

## Schmidt spectrum and mode convention

Δ=√((a−d)²+4|z|²), Λ+=(t+Δ)/2, Λ−=D/Λ+ (avoiding subtraction).
Return probabilities Λ±/t, coefficients sqrt(probabilities) and entropy in
**nats**, using zero log zero = zero. Exact repeated-spectrum flag uses the
integer discriminant, not a floating threshold. Nondegenerate leading eigenvector
is proportional to [Δ+a−d, 2 conj(z)] if a≥d, else [2z, Δ−a+d].
Normalize, then choose the larger-magnitude component's phase real nonnegative;
the index comes from exact diagonal comparison, not rounded norms. Exact equal
diagonal nondegenerate ties choose the first component for both modes. The
complement before gauge is [-conj(u₁),conj(u₀)]. Repeated spectrum uses e₀,e₁ as
an explicit convention, not unique physical eigenvectors. A change of basis
within the degenerate subspace changes the rank-one approximation but not the
optimal tail. Phase gauge is a chosen representative, not an observable.
For mode k, v_k=Aᵀ conj(u_k)/sqrt(Λ_k). For zero mode, return null; no invented
right basis. In this convention normalized A = Σ s_k u_k v_kᵀ, no conjugate
on the returned physical v. This distinction matters for complex amplitudes.
Rank-one reconstruction is s₀u₀v₀ᵀ, **not renormalized**. Its squared residual
should be λ− by the Schmidt/Eckart–Young rank-one identity; actual measured
residual is returned separately from spectral tail. Return numerical full
residual, left/right orthogonality squared, vector norm error (right
orthogonality 0 convention if no second mode). Guard full squared residual
≤1e−24, norm error≤1e−12, orthogonality squared≤1e−24 and tail absolute
discrepancy≤1e−12. These are practical checks, not rigorous interval enclosures
or a proof of machine arithmetic. Exact determinant and rank are not inferred
from rounded SVD thresholds.

Complexity in arithmetic operations O(N²) due to explicit Gram B and all
minors (N(N−1)/2 pairs), factor vectors O(N); output memory O(N²).
Tiny exact reference is scalar CPU oriented; no hardware acceleration or
performance speedup claim. Large tensor-network contractions/MPS/MPO,
general complex factorization, general channels, entropy inequalities and
device kernels are separate future work.

## Validation

- JS `js/linear-algebra/complex-schmidt.js` / package barrel; Python
  `python.complex_schmidt`; Rust `rust/complex_schmidt.rs` standalone both
  default and explicit 2021; Julia `julia/complex_schmidt.jl`; Wolfram
  `wolfram/ComplexSchmidt.wl`, source-only if runtime unavailable.
- Three committed fixture files, 58 cases: independent SymPy full density
  partial trace and exact characteristic spectrum, high precision projector
  construction (70 digits), NumPy LAPACK singular-value crosscheck. Default
  `python symbolic/complex_schmidt.py` read-only; `--write` regenerates.
  Cover phase/conjugation, repeated spectrum, rank one, determinant±1 stress,
  N=1..8, malformed/typed bounds and reconstruction. Actual cross-port
  tests compare exact certificates and numerical factors/tail.
- Lean `lean/ComplexSchmidt.lean`: explicit complex pair arithmetic, actual
  recursive finite Gram/minor sums and Cauchy–Binet determinant identity,
  rational nonnegative determinant, eigenvector formulas under exact root
  premise, spectrum/purity identity, orthogonal complement, conditional
  projection completeness and weighted tail-energy identity, structural pair
  count, kernel-checked Bell and rank-one examples. Does not claim arbitrary
  field order, full singular value optimality proof, actual square-root or
  floating-point proof, general tensor network convergence, nor proof of
  host-language parsers.
- Wolfram runner exits nonzero unless ReportSucceeded is true. Source only;
  no runtime assertion absent executable.
