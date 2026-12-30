# Perturbation and asymptotic certificates

Partial backend for #47 and #78: two deliberately contrasting, exact and bounded reference series. No general complex saddle, degenerate perturbation, resonant oscillator or multiscale solver is supplied.

## Gapped two-level system

`avoidedCrossingCertificate(gap,i,order)` represents a real symmetric matrix H=[[g,ε],[ε,−g]] with g>0 (unperturbed half-gap) and t=ε²/g²=i/8. Integer g=1..16, i=0..8, order=0..4 (highest power retained). Positive and negative eigenvalues are ±g√(1+t); the sign of ε does not change them. Degenerate g=0 rejects, since this parametrization does not cover the gap closure. Outside t≤1 rejects, even though the exact two-level eigenvalues exist there; the returned series is a small-coupling reference, not a degenerate/resonance solver.

Let c_j=binomial(1/2,j). Starting c_0=1, c_j=c_(j−1)(3−2j)/(2j). The backend stores c_j × 256 exactly, verifies divisibility, and uses the common term denominator D=256×8⁵=8,388,608. The returned `coefficients` include through order+1 (for the error estimate); `terms` include through order. `sum` and signed `next` are numerator of truncated S_n=Σ c_j t^j and next term at denominator D. For t≥0, the Taylor integral remainder has the sign of c_(n+1) and magnitude bounded by |c_(n+1)|t^(n+1), since |(d/dt)^(n+1)√(1+t)| is nonincreasing for t≥0. Thus the exact root lies between S_n and S_n+next/D; the root checker independently verifies both nonnegative endpoint squares bracket 1+t. Zero coupling gives an exact singleton enclosure. Even orders lie below and odd orders above the root.

`lower,upper` are normalized root numerators, `positiveLevelLower,positiveLevelUpper` scale the same enclosure by g, and the negative eigenvalue has the reflected interval. `residualNumerator/residualDenominator` is S_n²−(1+t), the normalized characteristic polynomial residual (denominator D²), not the eigenvalue error itself. Since |S_n−√(1+t)|=|residual|/(S_n+√(1+t)) with root≥1 and S_n>0, the residual also bounds absolute normalized error by |residual|/(S_n+1).

For 0≤t<1 the binomial series converges, and at t=1 it converges absolutely as the coefficients are O(j^(−3/2)); unlike a factorial asymptotic series, coefficients decrease and the returned enclosures nest. The implementation only certifies the bounded finite orders above, not an arbitrary-precision convergence routine.

## Real Laplace endpoint factorial series

`laplaceEndpointCertificate(x,n)` returns a signed remainder enclosure for
F(x)=x∫₀∞e^(−xt)/(1+t)dt=x e^x E₁(x), x=1..32, n=0..8 (number of terms). No quadrature or special-function evaluation is hidden in the backend.

Use the exact finite geometric identity
1/(1+t)=Σ_(j=0)^(n−1)(−t)^j+(−t)^n/(1+t).
For t≥0 the last term has sign (−1)^n and magnitude ≤t^n. Multiplying by the positive exponential weight x e^(−xt), integration gives Σ(−1)^j j!/x^j and a signed remainder bounded by n!/x^n, because x∫₀∞e^(−xt)t^n dt=n!/x^n (integration by parts, x>0). All bounds are valid at every admitted x, even when the truncation is a poor approximation. Return `denominator=x^n`, `sum` as the scaled numerator and `next=(−1)^n n!`; `lower,upper` bracket F(x) with that same denominator. Zero terms yield [0,1]. The rows [j,denominator,numerator,j!,(-1)^j] expose the actual scaled recurrence S_(j+1) numerator = x(S_j numerator + (−1)^j j!), denominator multiplied by x. The ratio of the magnitude of the term after next to the next term is (n+1)/x, returned as an exact numerator and denominator. For any fixed x, this ratio eventually exceeds one and the factorial series diverges; the bounds are asymptotic, not a convergent expansion or guaranteed monotone improvement. At small x the enclosure can be intentionally very loose (x=1,n=8 width 40320). For x→∞ fixed n it yields an O(x^(−n)) bound.

## Precision and evidence

All operations are exact bounded integers: perturbation endpoint squares and squared residual ≤(2D)²<2⁴⁸, scaled gap ≤32D; each coefficient product ≤256×8⁵. Laplace denominator ≤32⁸=2⁴⁰, and numerator absolute ≤Σ_(j=0)^7 j!×32^(8−j)<2⁴², next factorial ≤40320, so exact JS integer and Rust signed arithmetic suffice. Julia validates signed/unsigned/narrow values before conversion; bool and nonintegers reject. No unnecessary GPU/SIMD or performance claims.

JS, Python, Rust (standalone default and 2021), Julia use 230 deterministic shared exact fixtures and explicit invalid-domain/nested-root/series-divergence tests. Independent SymPy computes binomial coefficients and two-level characteristic determinant; independent factorial closed sums and 90-digit mpmath E₁ check the endpoint enclosure across all admitted x,n. Python execution compared to all 720 perturbation and 288 Laplace cases. Wolfram source and matching ReportSucceeded fail-exit runner supplied but runtime unavailable/unrun.

Lean formalizes the actual scaled binomial coefficient recurrence and kernel-decides the bounded square-root enclosure checks, proves squared-endpoint order and residual factorization, the two-level determinant, exact factorial/numerator/denominator/sign recurrences, factorial positivity and eventual term growth under the sufficient ratio condition, and integer and cleared-denominator rational geometric-remainder identities/bounds. The real-valued integration argument above is mathematical derivation, **not** claimed as formalized in Lean's integer-only model; no proof of compiler/runtime equivalence, arbitrary asymptotic expansion, or general convergence.
