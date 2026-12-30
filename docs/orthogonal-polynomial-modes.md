# Hermite and Laguerre reference modes

Partial backend for #40 and #88; no lab UI, publication or production activation. Existing elliptic API unchanged, with no dependency on the unmerged Legendre projection work.

## Contract

- Families `hermite` (physicists' Hₙ) and `laguerre` (ordinary Lₙ, parameter α=0); integer orders 0–12 inclusive. Hermite x ∈ [-8,8], Laguerre x ∈ [0,32]. Invalid family/order/NaN/out-of-domain inputs are rejected (Rust enum and usize encode some preconditions). Wolfram compares exact stored real bits at the boundaries using `SetPrecision[x, Infinity]` for approximate reals, preserving exact integer/rational input; its source fixtures include adjacent machine values inside and outside ±8 and 32.
- `orthogonalCoefficients(f,n)` returns ascending exact integer coefficients of Hₙ or **Qₙ=n!Lₙ**, not unscaled Laguerre. Coefficients are guaranteed to fit safe JS integers on the bounded orders (checked). Rust uses i64, Julia uses Int (validates the order before converting any bounded signed, unsigned or BigInt representation to Int), Python integer arithmetic. For Lₙ divide every Qₙ coefficient by n!.
- `orthogonalJet(f,n,x)` returns the ordinary polynomial value, first derivative and second derivative. The calculation advances (p, p′, p″) together, starting with p₋₁=0, p₀=1; the recurrence pₖ₊₁=(a+b x)pₖ−c pₖ₋₁ has (a,b,c)=(0,2,2k) for Hermite and (2k+1,−1,k²) for scaled Laguerre. The derivative steps include b pₖ and 2 b p′ₖ; for Laguerre divide each jet component by n!.
- `orthogonalNormSquared(f,n)` is ∫Hₙ² exp(−x²) dx = 2ⁿ n! √π over the real line, or ∫Lₙ² exp(−x) dx = 1 over [0,∞). `orthogonalMode` includes the square root of the weight divided by the square root of that norm. These are dimensionless models, not physical units or the general radial-hydrogen convention.
- Evaluation uses O(n) updates and O(1) auxiliary state, coefficients O(n²) operations and O(n) storage. The bounded reference does not claim uniform relative accuracy near roots or large cancellation, and does not extrapolate to high n or outside the chosen domain. Recurrence avoids expanded-polynomial Horner cancellation but is not a proof of floating-point stability. A one-step exact perturbation identity is formalized; cumulative machine error bounds, recurrence direction selection, asymptotics and arbitrary precision runtime evaluation are not provided.

## Evidence and boundaries

`symbolic/orthogonal_polynomials.py` independently builds polynomials using SymPy Hermite and Laguerre definitions, verifies their differential equations, all 13×13 weighted inner products for each family through exact Gaussian/exponential moments, and 234 exact-value/derivative and 80-digit weighted mode reference points spanning boundaries, roots and interiors. It checks committed TSV fixture reproducibility and Python results. Relative accuracy is deliberately not demanded near polynomial zeros; tolerances include an absolute coefficient cancellation scale and explicit floors, not a formal FP bound. All fixture coefficients fit exact integer range; exhaustive integer coefficient updates through n=12 have maximum sum of absolute intermediate terms 13,305,600 for Hermite and 35,565,868,800 for scaled Laguerre (well below 2⁵³). Cross-language tests check same TSV and invalid inputs.

`lean/OrthogonalModes.lean` is a faithful exact rational state recurrence and coefficient algorithm; proofs include finite support and exact degree/leading term, equality of coefficient evaluation and recurrence for all orders, Hermite parity and two derivative identities, scaled Laguerre derivative relation and origin normalization, both differential equations, exact step count and additive perturbation identity. Exact weighted moment summation is implemented and seven specific low-order orthogonality/norm certificates are kernel-checked. Full general orthogonality is independently checked over the bounded family by SymPy, not claimed as a general Lean theorem; a proof connecting all actual machine operations and error bounds is not supplied. Lean does not model floating arithmetic or exp/sqrt normalization.

Commands from repository root:

- `npm test`
- `python3 -m unittest discover -s tests -p 'test_*.py'`
- `python3 symbolic/orthogonal_polynomials.py` (use `--write` only for intentionally regenerating fixtures)
- `for f in rust/*.rs; do rustc --test "$f" -o /tmp/mathkit-rust-test && /tmp/mathkit-rust-test || exit; done`
- `for f in tests/*.jl; do julia --startup-file=no "$f" || exit; done`
- `for f in lean/*.lean; do lean "$f" || exit; done`
- `(cat lean/OrthogonalModes.lean; grep '^theorem ' lean/OrthogonalModes.lean | sed -E 's/^theorem ([^ ]+).*/#print axioms MathKit.OrthogonalModes.\1/') | lean --stdin`
- `wolframscript -file tests/orthogonal_polynomials.wl` (source supplied, **not executed**: no Wolfram runtime in validation environment).

Executed local results: Node 72 tests, Python 35 tests, Rust 30 tests, Julia 1,985 assertions (200 additional order representation and rejection checks), 572 independent reference cases. All nine Lean files compiled; all 36 named theorems in the new file axiom-audited without sorryAx. Node 24.24.0, Python 3.12.16, Rust 1.101.0, Julia 1.11.7, Lean 4.36.0, SymPy 1.14, mpmath 1.3.0. Wolfram source only.

No GPU/SIMD claim: bounded individual recurrence is sequential (≤12 steps), no meaningful measured workload or GPU available. A future batched mode-grid evaluation may vectorize across independent x points; require measured speed and parity, not decorative paths.

Remaining #40/#88: ordinary/associated Legendre (coordinate and branch choices, separate from #107 shifted projections), Bessel, Airy, spherical harmonics, generalized Laguerre, hypergeometric/elliptic functions beyond existing APIs, addition theorems, high-order stable/semi-asymptotic algorithms, root solvers, orthogonal expansion truncation/conditioning, deliberate visual exploration and accessibility. No issue is closed by this draft.
