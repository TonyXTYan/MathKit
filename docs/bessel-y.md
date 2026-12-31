# Bounded integer cylindrical Bessel Y

Partial #40 backend depth, stacked explicitly on the reviewed #169 Bessel J branch and its exact jet API. This adds the singular complementary radial solution on the positive real branch, not a duplicate J implementation. Integrate #169 first. No production UI or Pages.

## Domain and API

- `besselYCoefficients(n,terms)`: integer |n|≤16, 1≤terms≤12. Exact rational singular coefficients and powers (in powers of x/2), and harmonic regular weights H_j+H_(|n|+j), with negative-order sign separate. Ratios are strings in JS/Python/Wolfram, native exact integers in Rust/Julia. They do not include the common π factor and Euler gamma, which are not rational.
- `besselYJet(n,x)`: finite positive real x∈[2^-30,8], integer |n|≤16. Origin and all negative arguments are explicitly refused; the singular positive limit is not a finite value at zero. J_n and derivatives are directly reused from the reviewed J API; negative orders use the common factor (-1)^|n|. No negative/complex argument branches, general order, Hankel/modified Bessel or asymptotic regime. No Y-root enumeration in this slice.

## Formula and derivative recurrence

Set k=|n|. Use [DLMF 10.8.1](https://dlmf.nist.gov/10.8.E1): a finite singular Laurent part with positive magnitudes `(k-j-1)!/j! × (x/2)^(2j-k)` (0≤j<k, common factor −1/π), logarithmic `2 ln(x/2) J_k/π`, and regular correction `−1/π × Σ (H_j+H_(k+j)−2γ) (-1)^j (x/2)^(k+2j)/(j! (k+j)!)`. The regular sum takes exactly 97 terms, including j=0. Native recurrence multiplies the singular term by x²/[4(j+1)(k-j-1)] and regular term by −x²/[4(j+1)(k+j+1)]. Harmonic increments are exact in the coefficient API and binary64 in the numerical recurrence. γ≈0.5772156649015329 is a binary64 constant in native ports; the Wolfram source uses exact stored argument and higher-precision special constants/series terms, with actual parent J machine jet and machine result.

Differentiate each actual monomial term t of power p using `p t/x` and `p(p−1)t/x²`. Logarithmic product rule uses J/x plus ln(x/2) J′ and 2 J′/x−J/x²+ln(x/2) J″. Compensated accumulation (Python fsum) preserves sum contributions without forcing near-zero results to exact zero.

The regular series has rapidly decreasing exact magnitudes past the omitted index 97. For j≥97 and x≤8, factorial recurrence ratio ≤ x²/[4(j+1)(k+j+1)]≤64/(4×98²); positive harmonic weight grows by less than a factor 2, and derivative power factors by less than 2 per step, so a conservative common geometric ratio for the omitted regular terms is `x²/[(j+1)(k+j+1)]<1`. The first omitted term divided by one minus this ratio bounds that exact series tail; J's independent omitted tail is in the parent API. This is not an outward-rounded floating computation bound. Absolute numerical rounding may dominate very small exact tails.

## Diagnostics and limitations

`absoluteRoundoffIndicators` combine practical mass-based rounding estimates and the parent J indicators propagated through the log product. `relativeResolved` requires the magnitude to exceed 100 times its indicator; `relativeIndicators` is null otherwise. The returned approximate signed value is always available for plotting but its sign and relative digits are deliberately **not resolved** near a zero when this guard fails. Indicators are practical, not rigorous error bounds; exact high-precision sign can differ near cancellation. They do not certify relative accuracy or every result.

`scaledWronskian = x(JY′−J′Y)`, expected 2/π by [DLMF 10.5.2](https://dlmf.nist.gov/10.5.E2), with residual. `normalizedOdeResidual` is `(x²Y″ + xY′+(x²−n²)Y) / Σ |three terms|` when the denominator is nonzero. Both are diagnostics computed from approximate values, not independent certificates of global or pointwise accuracy; a small residual need not prove correctness. The singular solution can be enormous but remains finite in the chosen domain, and the bounded recurrence avoids singular overflow.

## Exact Lean scope

Actual rational harmonic recurrence, exact normalized Laurent/regular coefficient recurrences and their term correspondence, internal ODE coefficient cancellation, logarithmic/regular forcing cancellation (symbolic gamma arbitrary), bounded exact singular/log boundary check for orders 1–16, monomial derivative weights, log-product ODE identity, and scaled Wronskian derivative zero conditional on two exact ODE jets and nonzero x. Finite indexed sum and contribution count. No arbitrary transcendental, convergence, analytic Wronskian value or floating accuracy theorem. The analytic series/limiting identities are mathematical reference facts, not claimed as Lean formalizations of special functions.

## Validation

Independent 100-digit mpmath Y/J and derivative neighbors, SciPy yv/yvp, exact Fraction harmonic/singular coefficient fixtures, and independent high-precision Wronskian identities. SciPy zero/derivative-zero estimates are used only as test centers, with both adjacent binary64 values. Reuse verified parent J API; no new DFT/etc dependency. Fixed reference files are regenerated only with explicit `--write`.

Run `node --test tests/special-functions/bessel-y.test.mjs`, `python -m unittest discover -s tests -p test_bessel_y.py`, `rustc --test rust/bessel_y.rs` (default and explicit 2021), `julia tests/bessel_y.jl`, `python symbolic/bessel_y.py`, `lean lean/BesselYReference.lean`. Wolfram `wolframscript -file tests/bessel_y.wl` source runner uses ReportSucceeded and fails on unsuccessful test report; unrun where proprietary runtime absent. Actual scalar bounded evaluation uses no SIMD/GPU acceleration; independent batched arguments are future vectorization candidates, not a hardware throughput claim. Separate production UI and owner review gate.
