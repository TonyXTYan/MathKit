# Bounded CSR and finite symmetric spectral/Krylov reference

Partial #43/#73/#85. Existing main dense solver/rotation and #101 exact RREF/#105 SVD-PCA-least-squares remain independent. No unbounded operator, full spectral theorem, matrix function, general SPD or production UI claims.

## Exact CSR contract

Inputs are zero-based canonical CSR objects with rows/cols integers 1…256, rowPtr length rows+1, first=0/end=nnz, monotone pointers bounded by nnz, nnz≤4096, columns in [0,cols), strictly sorted and unique within each row, nonzero integer values magnitude≤10⁶. Empty rows and all-zero matrices are allowed. Noncanonical duplicates, unsorted columns, explicit zeros and invalid shape/scalar domain reject instead of being silently combined. Python uses dictionaries, Rust Csr struct, Julia NamedTuple; all array/scalar inputs are validated and converted to bounded 64-bit integer values before Julia indexing. Caller input unchanged.

- canonicalCsr validates and returns a defensive copy.
- csrMatvecExact computes A x for integer x of length cols and magnitude≤10⁶, no dense expansion. Each intermediate absolute row sum ≤256×10¹²=2.56×10¹⁴ <2⁵³; exact integer results in all ports. Validation and multiplication O(rows+nnz), output O(rows), JS/Python/Julia defensive copies cost O(nnz).
- csrTransposeExact counts entries per column, prefix sums pointers, stable places entries scanning original rows ascending. O(rows+cols+nnz), transpose canonical, zero entries/empty rows preserved; double transpose exactly recovers canonical input. CSR validity and arithmetic independent of numerical iterative paths.

## Symmetric certificate and power iteration

Spectral domain further requires exactly symmetric square n≤32 and integer matrix values |Aij|≤1000 (verify against canonical transpose). Gershgorin lower/upper computed exactly from diagonal±sum absolute off-diagonal. These are conservative symmetric spectral bounds, not actual smallest/largest eigenvalues.

csrRayleighCertificate accepts nonzero integer x of magnitude≤1000; A x exact integer, xx=x·x>0, xy=x·A x, yy=A x·A x. Returns reduced rational [numerator,positive denominator] for quotient λ=xy/xx and **normalized squared residual** (yy*xx−xy²)/xx² = ||Ax−λx||²/||x||². Also normSquared, exactEigenpair flag (true exactly if residual numerator 0), lower/upper and exact image. JS BigInt/Rust i128/Julia BigInt/Python integers; BigInt values require explicit conversion for JSON/display. Bounds: |Ax_i|≤32×10⁶, xx≤32×10⁶, yy≤32(32×10⁶)², |xy|≤32×1000×32×10⁶; products ≤1.048576×10²⁴ <2⁸⁰. Exact residual certificate arithmetic; for a real symmetric matrix a spectral eigenvalue is within sqrt(normalized squared residual), under orthonormal eigenbasis expansion. Not an eigenindex/eigenvector accuracy guarantee without isolation.

csrPowerSequence runs 0…128 normalized iterations on same symmetric CSR with nonzero bounded integer initial vector |x_i|≤1000. Starts L2-normalized; A v via compensated row sum, trace at initial and after each update yields Rayleigh and residual = ||Av−λv||/||v||. If computed image norm zero, returns zero-image and current direction (not a fabricated dominant eigenvalue); otherwise status iterations with actual iteration count and final vector. Negative dominant eigenvalue can alternate sign; repeated magnitude can cycle and initial direction orthogonal to dominant eigenspace may never reach it. No automatic convergence claim. Modal convergence ratio proof assumes nonzero dominant coefficient/eigenvalue and spectral gap |μ/λ|≤ρ<1. Exact formulas separate from floating output; no FP enclosure at cancellation roots or repeated eigenvalues.

## Sparse CG with explicit conservative SPD gate

csrConjugateGradient requires same symmetric spectral domain and **positive Gershgorin lower bound** (strict positive diagonal dominance is sufficient SPD; SPD matrices outside this gate intentionally rejected). RHS integer |b_i|≤10⁶, initial x=0, iterations 0…128, relative tolerance [10⁻¹²,1]. Handles b=0 directly; tolerance=1 may converge at x=0 by requested criterion. Uses standard unpreconditioned conjugate gradient: p0=r0=b; alpha=(r·r)/(p·Ap), x+=alpha*p, r' =r−alpha*Ap, beta=(r'·r')/(r·r), p'=r'+beta*p. Compensation for dot and sparse products; breakdown on nonpositive denominator/zero recurrence norm if recomputed true residual fails criterion or nonfinite iterate. Trace records initial and each updated true residual recomputed as ||b−Ax||, not only recursive residual; nominal errorBound=residual/Gershgorin lower. Status converged only if measured true residual meets tolerance*||b||, otherwise iterations or breakdown. The exact inequality ||e||≤||r||/lower holds for actual SPD coercivity in exact real/rational model; reported numerical bound is not outward-rounded enclosure. No arbitrary SPD convergence theorem, preconditioner, restart, or nonnormal/GMRES/Lanczos/Arnoldi claim. Per iteration O(nnz+n), trace bounded.

## Verification

symbolic/csr_spectral.py independent exact dense SymPy matrices for CSR transpose/matvec and Rayleigh/residual, NumPy symmetric eigenvalues to check residual spectral neighborhood and Gershgorin bounds, 100-digit mpmath power/CG traces and independently solved SymPy exact linear-system comparison. 104 exact and 230 high-precision iterative fixture cases include maximum 256×256/4096 nnz, rectangular/empty rows, diagonal, negative dominant, equal-magnitude and near-repeated eigenvalues, deliberately wrong dominant initial direction and zero image, conservative SPD rejection, zero RHS, max iterations/tolerance, actual recomputed residual and coercive error bound. Tests compare integer exactness or explicit floating absolute/relative tolerances. 

lean/CsrSpectral.lean exact rational model: canonical row sorted/nonzero checker, flattened pointer slice length/count, sparse row-dot dense sum equivalence; stable transpose row-order filter/map, adjoint and dense entry transpose/double transpose; exact Rayleigh/residual formula, Cauchy nonnegative, zero residual iff eigenpair, conditional spectral-neighborhood certificate under supplied eigenbasis; modal power ratio and gap bound plus actual sparse power action on eigenvector; symmetric Gershgorin lower/upper quadratic enclosure, actual CSR coercivity/error bound; conditional CG residual orthogonality, conjugacy, along-line energy minimization and actual linear residual update. No proof of general finite spectral theorem, full CG convergence or machine FP implementation. All 62 named theorems compiled and axiom-audited without sorryAx, nine repo Lean files compiled.

Commands from repo root:

    npm test
    python3 -m unittest discover -s tests -p 'test_*.py'
    python3 symbolic/csr_spectral.py
    for f in rust/*.rs; do rustc --test "$f" -o /tmp/mathkit-rust-test && /tmp/mathkit-rust-test || exit; done
    for f in tests/*.jl; do julia --startup-file=no "$f" || exit; done
    for f in lean/*.lean; do lean "$f" || exit; done
    (cat lean/CsrSpectral.lean; grep '^theorem ' lean/CsrSpectral.lean | sed -E 's/^theorem ([^ ]+).*/#print axioms MathKit.CsrSpectral.\1/') | lean --stdin
    wolframscript -file tests/csr_spectral.wl

Executed Node 73/Python 36/Rust 31 tests, Julia 5557 assertions, 104 exact +230 high-precision fixtures, 62 proof audits. Node24.24.0/Python3.12.16/Rust1.101.0/Julia1.11.7/Lean4.36.0/SymPy1.14/NumPy2.3.5/mpmath1.3.0. Wolfram source and fixture runner supplied but NOT executed; no runtime.

CPU smoke Node 24.24 (10 warmup calls, median 5 batches×50, includes validation): n=256/4096 nnz matvec 0.2410ms, transpose 0.2130ms; n=32 band matrix Rayleigh 0.0215ms, power24 0.1235ms, CG 0.1697ms. Actual CPU reference timing only; no GPU/SIMD execution or performance claim. Larger sparse/grid batches worthwhile for accelerator work with actual parity/throughput tests; hardware absent.

Remaining #43/#73/#85: Hermitian complex/normal/nonnormal and spectral pollution/unbounded domains, eigenpair isolation/subspace certificates, resolvent/matrix exp/generalized eigen, Lanczos/Arnoldi/GMRES/preconditioners, broad SPD gate (e.g. Cholesky), certified FP/outward residual bounds and larger sparse storage/performance, visual prototypes. No issue closure, merge, promotion or GitHub Pages activation.
