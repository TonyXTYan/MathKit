# Cylindrical Bessel J: bounded integer-order reference

This is a **partial backend** for #40. It implements cylindrical first-kind integer J, its first two argument derivatives, exact normalized power-series coefficients, a bounded sign scan for the first requested positive numerical zero candidates, and a radial-mode normalization estimate. Bessel Y, modified/general/complex orders, uniform large-order asymptotics, rigorous floating root isolation, and UI remain outside this draft.

## Domain and API

- `besselSeriesCoefficients(n, terms)`: integer `-16 ≤ n ≤ 16`, `1 ≤ terms ≤ 12`. Returns exact normalized coefficient numerator/denominator strings (native integer types in Rust/Julia), including negative-order sign; polynomial expansion is `leadingNumerator / leadingDenominator * x^|n| * Σ c_j x^(2j)`. The leading denominator is `2^|n| |n|!`.
- `besselJJet(n,x)`: finite real `x=0` or `2^-50 ≤ |x| ≤ 40`; rejects nonfinite/out-of-domain inputs. JS/Python/Rust/Julia evaluate binary64; Wolfram uses stored machine argument with higher-precision intermediate reference arithmetic, rounds outputs to machine. Origin values are analytic, including exact zero components. Integer/order and argument parity are applied to the derivative with the extra chain-rule sign. Signed zero is not a meaningful separate branch.
- `besselPositiveZeros(n,count)`: one to three requested positive roots, observed sign scan on `[0.25,40]` with step 0.25, at most 80 bisection updates per sign bracket. `complete-scan` means the requested number of observed candidates was found; it does **not** assert general root completeness, uniqueness, or that no roots occur between scan points. `partial-scan` reports fewer. Certificate fields refer only to the backend's **computed signs**, finite residual ≤2e-12, and candidate inside refined machine bracket. A high-precision true zero can lie outside a tiny refined machine bracket when rounding changes sign; use scan brackets for coarse visual context, not rigorous isolation.

## Algorithms and diagnostics

For positive argument and `x≤max(6, |n|/2+4)`, use the normalized series recurrence `c_0=1; c_(j+1)=-c_j/[4(j+1)(|n|+j+1)]` and its differentiated terms, evaluated as 97 contributions including j=0. For argument-power `p=n+2j`, derivative weights are p and p(p−1), with leading scales divided by x and x² separately. Native ports use compensated summation (Python uses fsum). The normalized recurrence avoids subtracting nearly equal order-neighbor terms in the tiny-argument regime. The analytic omitted-tail log indicator is computed from the first omitted term and a common conservative geometric ratio for the three differentiated series; it is a floating evaluation of an analytic exact-arithmetic bound, **not** outward-rounded floating certification.

For larger arguments, use the periodic integral mean of cos(nθ−x sinθ) over θ, and the integrand derivatives sinθ sin(phase) and −sin²θ cos(phase). The 256-point periodic trapezoid and an independent 128-point sample comparison are evaluated. Cardinal sine values are exact at j=0, N/4, N/2, 3N/4. The exact Fourier alias identity follows from averaging roots of unity: only integer frequency multiples of N survive. Differentiated modes shift the Bessel index by at most two. With L=N−n−2, bound all possible aliases conservatively using

`|J_k(x)| ≤ (|x|/2)^k/k! · exp(x²/[4(k+1)])`

and the geometric ratio `|x|/[2(L+1)]<1`. The returned log bound includes a factor 2 for both frequency directions and all higher integer modes; derivative-neighbor coefficients have total absolute weight ≤1. This is the analytic exact sampling tail bound, not the floating error. For small results or near roots, relative error and sign are not guaranteed. `absoluteRoundoffIndicators` are scale/mass-based practical numerical diagnostics, not rigorous error enclosures; `relativeResolved` compares absolute result to 100 times the indicator, and can be false at mathematically exact zero. Positive very small values should be interpreted in the stated precision. A 128/256 agreement does not independently certify floating accuracy.

At an **exact** positive zero α of J_n, the radial unit-disk norm is `∫₀¹ r J_n(αr)² dr = J_n'(α)²/2`. Distinct orthogonal radial Dirichlet modes of fixed order have zero weighted overlap. The returned `radialNormAtRootEstimate` substitutes the numerical root and derivative, not a quadrature or general orthogonality certificate.

## References and proof boundary

Primary mathematical references: [DLMF §10.2](https://dlmf.nist.gov/10.2), [§10.6](https://dlmf.nist.gov/10.6), [§10.9](https://dlmf.nist.gov/10.9), [§10.22](https://dlmf.nist.gov/10.22). Independent fixtures: exact factorial fractions, 100-digit mpmath values with neighboring-order derivative identities, independent SciPy jv/jvp/jn_zeros, and 36 direct high-precision weighted radial integrals. Frozen reference files regenerate only with explicit `--write`.

Lean provides executable exact rational coefficient and term recurrences, internal coefficient cancellation of x²J″+xJ′+(x²−n²)J, derivative weights, parity, origin, finite geometric-bound algebra, geometric sum cancellation (rational scalar model, not general complex/transcendental formalization), exact sign-preserving midpoint refinement conditional on a nonzero computed midpoint, and radial norm nonnegativity/sign invariance. It does not prove the binary64 algorithm's error, general analytic convergence, complex Fourier aliasing, the analytic normalization theorem, or genuine root isolation.

## Validation and performance

JavaScript, Python, standalone Rust (default/2021 editions), Julia and Wolfram source share bounded semantics, with reference fixtures in `tests/special-functions/bessel-j-fixtures-*.txt`. Run `node --test tests/special-functions/bessel-j.test.mjs`, `python -m unittest discover -s tests -p test_bessel_j.py`, `rustc --test rust/bessel_j.rs`, `julia tests/bessel_j.jl`, `python symbolic/bessel_j.py`, and `lean lean/BesselJReference.lean`. Wolfram runner `wolframscript -file tests/bessel_j.wl` is source-only where the proprietary runtime is unavailable and exits nonzero on a failed TestReport.

Current bounded scalar routines use no GPU or SIMD acceleration. Independent periodic quadrature evaluations can be vectorized later; no hardware throughput or GPU speed claims. No production lab or Pages activation. The subject registry changes should be unioned with other independently staged special-functions drafts when integrating.
