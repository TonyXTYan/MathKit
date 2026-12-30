# Finite random matrices and spectral diagnostics

Backend slice of #83. No lab UI or Pages deployment. See
[JavaScript](../js/linear-algebra/random-matrices.js),
[Python](../python/random_matrices.py), [Rust](../rust/random_matrices.rs),
[Julia](../julia/random_matrices.jl), [Wolfram](../wolfram/RandomMatrices.wl)
and [Lean](../lean/RandomMatrices.lean).

## Ensemble and reproducibility conventions

* GOE: real symmetric n×n, upper-triangular independent standard normals
  in row-major order, diagonal multiplied by √(2/n), off-diagonal by 1/√n.
* GUE: Hermitian n×n, upper-triangle row-major, diagonal real variates
  multiplied by 1/√n and each off-diagonal real and imaginary variate
  multiplied by 1/√(2n). Lower triangle is the complex conjugate.
* Real Wishart: X is n×m with row-major independent standard normal entries,
  W=XXᵀ/m. Rank ≤ min(n,m); m<n permits exact zero modes in exact arithmetic.

Input APIs are `ensembleMatrix(kind,n,m,z)`, `ensembleNormals(kind,n,m,seed)`,
`ensembleSpectrum(kind,n,m,z,edges)`, `spectralHistogram(values,edges)`
(JS camel case; other ports use snake case, Wolfram Pascal case; Rust enum
`Ensemble::{Goe,Gue,Wishart}`). The first takes explicit independent
normal variates (or deterministic experimental inputs), returning real and
imaginary matrices. The seed helper is a reproducible pedagogical generator:
32-bit LCG x←1664525x+1013904223 modulo 2³², u=(x+0.5)/2³²,
Box–Muller pairs cos then sin, final surplus discarded. This is not
cryptographic randomness or a high-quality research RNG. Use externally
generated normal variates for serious sampling; seed helper makes no claim
of independent draws or asymptotic tests. Normal values are binary64,
bounded by |z|≤10⁶ and zero or |z|≥10⁻⁷⁰ to avoid a silently underflowing
Gram/Frobenius calculation. n=1…16, m=1…32; for GOE/GUE m=n.
For the public bounded symmetric eigenpair and finite spectral APIs, see [spectral depth](symmetric-spectral-depth.md); the original ensemble API remains unchanged.

The cyclic Jacobi solver (JS/Python/Rust/Julia) scales by maximum absolute
matrix entry; zero matrix returns zeros. At most 80 sweeps, rotating each
upper entry exceeding 2×10⁻¹⁵ in scaled coordinates. Stable tangent
2b/(d+sign(d) hypot(d,2b)), sign(0)=+1, d=Aⱼⱼ−Aᵢᵢ.
Return sorted diagonal only when largest off-diagonal magnitude ≤2×10⁻¹⁵; the public eigenpair option accumulates the same rotations into Q, not a second eigensolver.
otherwise fail explicitly. Exact orthogonal rotations preserve trace and
Frobenius norm; this stopping condition is not a proven binary64 error bound.
At most 32 rows after GUE realification B=[[Re H,−Im H],[Im H,Re H]];
exact eigenvalues occur in equal pairs. Adjacent sorted pairs must agree
within 10⁻¹¹ times original maximum entry magnitude, then are averaged.
Numerically tiny roots (including Wishart rank deficiency) may have either
sign due to absolute error; no relative accuracy for near-zero eigenvalues.
No clipping, artificial degeneracy splitting or exact PSD claim. Wolfram
uses scaled built-in Eigenvalues of the Hermitian matrix instead, source
only, with matching diagnostics and explicit input guards.

The spectra provide adjacent sorted spacings (no unfolding), direct
normalised trace moment1=Tr H/n, moment2=Tr H²/n (Hermitian Frobenius
energy), and histogram counts. Interior bins are [edgeᵢ,edgeᵢ₊₁), last bin
includes final edge, separate below/above counts. 2…129 strictly increasing
finite binary64 edges; at most 16 finite values. Integer inputs are
converted to binary64 before monotonicity and ownership tests; adjacent
integers can coincide above 2⁵³. Points near edges may fall
on different sides across numerical solvers. Counts plus outside counts
equal n. Histogram is counts, not a normalised probability density.

## Finite expectations and large-matrix comparisons

For genuinely independent zero-mean, unit-variance normals, GOE/GUE
E[Tr H/n]=0; GOE E[Tr H²/n]=1+1/n by diagonal variance 2/n,
off-diagonal variance 1/n. GUE has E[Tr H²/n]=1.
For real Gaussian Wishart, E[Tr W/n]=1 and E[Tr W²/n]=1+(n+1)/m:
E[Wᵢᵢ²]=1+2/m and E[Wᵢⱼ²]=1/m (i≠j). These are expectation identities,
not a guarantee for an individual finite sample. They use Gaussian fourth
moment 3 for the diagonal Wishart calculation.

For comparison only, the asymptotic Wigner semicircle density
ρ(x)=√(4−x²)/(2π) for |x|≤2 (zero outside), and Marchenko–Pastur density
ρ(x)=√((b−x)(x−a))/(2πcx) for a<x<b and x>0, with c=n/m,
a=(1−√c)², b=(1+√c)², plus atom mass max(0,1−1/c) at zero. The MP
continuous component has mass min(1,1/c). These are large-size reference
laws, not finite-N densities or numerical convergence certificates. Finite
spacing, unfolding, universality and broader spectral theory remain open.

## Evidence and limitations

The independent [NumPy/SymPy oracle](../symbolic/random_matrices.py)
constructs ensemble matrices by NumPy indexing/Gram products and computes
eigvalsh and traces independently of the Jacobi kernel. It additionally
checks the symbolic 2×2 Hermitian realification characteristic-polynomial
square and three 80-digit mpmath seed references (0, 42, 2³²−1),
with independent closed-form LCG arithmetic. Run `python symbolic/random_matrices.py` (NumPy/SymPy installed);
`--write` regenerates the checked fixtures. Includes zero, rank-one,
seeded, nonsymmetric raw variates, random extreme sizes and scales; 245
independent cases, 185 shared portable cases with bins intentionally away
from numerical boundaries. Observed Python max scaled eigen error
1.066×10⁻¹⁴, max scaled trace moment discrepancy 3.997×10⁻¹⁵.
Tests use scale-relative 2×10⁻¹² absolute tolerance (trace² relative
to scale²), not a universal mathematical error guarantee. Explicit
histogram-edge and invalid-input tests supplement the spectra.
The Lean file formalises exact symmetric/skew/Gram construction, draw
counts, exact realification trace/Frobenius identities, normalised plane
rotation invariants, finite expectation moment algebra under stated
Gaussian moment hypotheses, bounded bucket and tally conservation. It does not
prove floating-point convergence, generic Hermitian eigenvalue pairing,
independence of the seeded stream, or asymptotic laws. GPU/SIMD not
implemented in this small scalar branch; genuine batched acceleration,
large-N research-grade random generators and convergence benchmarks
remain follow-ups, not implied by source parity.

Wolfram runtime is unavailable; its fixture runner uses ReportSucceeded
to fail on any test failure, but is source-only. All other results below
are recorded after local execution.

* `npm test`: 72 passed (2 new).
* `python -m unittest discover -s tests -p 'test_*.py'`: 35 passed (2 new).
* `rustc --test rust/<module>.rs` for every standalone module, both
  default and explicit 2021 editions: 30 tests passed per edition.
* Julia 1.11.7 all `tests/*.jl` scripts: 1,293 assertions (938 new).
* Lean 4.36.0 all `lean/*.lean` compile; 22 new theorem axiom reports,
  only standard propext/Classical.choice/Quot.sound or none; no sorryAx.
* Independent NumPy 2.3.5, SymPy and 80-digit mpmath checks passed.
* Wolfram: source only, runtime unavailable.
