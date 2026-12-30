# Exact tolerance witnesses and finite function-space projection

A partial backend for real analysis (#23) and functional analysis (#22).
No UI, Pages, arbitrary theorem engine, or dependency on the other draft
backends. The supported cases are exact mathematical examples, useful
for learning why an approximation works; numerical sampling is never
evidence of a universal limit. Unsupported function classes need their
own explicit model and proof.

## Epsilon–N and epsilon–delta

The JavaScript subject entry point is `@tonyxtyan/mathkit/analysis`.
The tolerance is `epsilon=p/q>0` with integer p,q in [1,1000000].
`sequenceWitness(kind,p,q)` returns the **minimum** nonnegative integer
N for all n≥N, where kind is `reciprocal` for a_n=1/(n+1) or
`half-geometric` for a_n=2^(-n). For reciprocal, require
q < p(n+1), so N=⌊q/p⌋; equality does not pass the strict inequality.
For half-geometric, require q < p2^n and scan from zero; n=20 is
guaranteed valid because 2^20>1000000 and p≥1.
`checkSequenceWitness(kind,p,q,n)` checks an arbitrary candidate
0≤n≤10^12 by integer cross multiplication; for half-geometric n≥20
the proven bound is used rather than constructing an enormous power.
A failed check gives that n itself as an exact counterexample, not just
a failed search.

For f(x)=a x²+b x (a constant offset cancels), `quadraticDelta(a,b,c,p,q)`
returns an exact pair [numerator,denominator] (not necessarily reduced)
for integer a,b,c∈[-1000,1000], centre c. Set
L=|a|(2|c|+1)+|b|, delta=min(1,epsilon/(L+1)). If |h|<delta then
|f(c+h)-f(c)| ≤ L|h| < epsilon. For h=0 or L=0 the difference is exactly
zero; the bound remains valid. This is a conservative sufficient
tolerance, not a search for the optimal delta.
`checkQuadraticDelta(a,b,c,p,q,num,den)` accepts a positive candidate
ratio whose integer components are each ≤10^13 if num≤den and
q L num≤p den. The weak product inequality is sufficient because
|h|<delta is strict (if L=0, the difference is zero).
A rejection means this sufficient certificate does not hold; it is
**not** proof that the proposed delta fails. JavaScript accepts safe
integer Numbers or BigInt components for the candidate.

## Pointwise versus uniform

For f_n(x)=x^n on [0,1], n≥0 with 0^0=1, the limit is zero on [0,1)
and one at x=1. `pointwisePowerWitness(a,b,p,q)` takes a rational point
x=a/b with 0≤a≤b≤10^6, b≥1, and returns limit and conservative N.
For x<1, use the exact inequality

    x^n (1+n(1-x)) ≤ 1.

Then N=ceil(bq/((b-a)p)) ensures 1+n(1-x)≥1+q/p for n≥N,
which gives the strict bound x^n<epsilon. For x=1, N=0.
The integer ceiling is computed exactly; N≤10^12.
`checkPointwisePowerWitness(a,b,p,q,n)` checks arbitrary candidate
indices against the analytical sufficient bound
q b < p(b+n(b−a)) for x<1, or trivially passes for x=1; this condition
is monotone in n. A negative result is not an exact pointwise
counterexample (the bound can be conservative).
For real x<1 the same elementary inequality gives a finite bound
depending on x; the API accepts rational x only.

Despite pointwise convergence this sequence does not converge
uniformly: for every n≥1, choose x_n=(2n−1)/(2n), where the limiting
function equals zero. Bernoulli gives

    x_n^n ≥ 1-n(1-x_n)=1/2.

Thus at epsilon=1/2 the strict uniform requirement fails for every
candidate N by choosing n≥max(1,N). `nonuniformPowerWitness(n)`
returns the exact rational point and guaranteed error lower bound,
for n∈[1,10^6]; proof applies to all positive n. The supremum error
is one on [0,1), not attained there at any finite n. At x=1 error is
zero. This is distinct from a finite sample grid missing the narrow
boundary region.

## Finite Legendre projection

The exact fixed finite space is real-valued polynomial functions of
degree at most four on [0,1], with L² inner product
⟨f,g⟩ = integral_0^1 f(x)g(x) dx. Inputs are one to five integer
coefficients in ascending powers of x, each in [-1000,1000], padded
with zeros. For integer coefficient vectors a,b write D=2520,
lcm(1,...,9). Then

    dotScaled(a,b) = sum_i,j a_i b_j (D/(i+j+1)) = D ⟨f,g⟩.

`polynomialInnerProductScaled(a,b)` returns this exact integer.
The projection basis is shifted Legendre L_k(x)=P_k(2x−1),
k=0,...,4, with squared norm 1/(2k+1) and zero cross-products.
With m∈[0,5] retained modes, `finiteLegendreProjection(a,m)`
returns the following scale and integer data:

| Field | Divide by | Mathematical quantity |
| --- | --- | --- |
| scale | — | D |
| basisCoefficientsScaled | D | c_k=(2k+1)⟨f,L_k⟩ |
| projectedScaled | D | polynomial power coefficients of g=sum c_k L_k |
| residualScaled | D | polynomial coefficients of r=f-g |
| normSquaredScaled | D³ | ⟨f,f⟩ |
| projectionNormSquaredScaled | D³ | ⟨g,g⟩ |
| residualNormSquaredScaled | D³ | ⟨r,r⟩ |
| residualInnerProductsScaled | D² | ⟨r,L_k⟩ for retained k (all zero) |

All arrays of polynomial coefficients are padded to length five.
Zero retained modes gives g=0; five reconstruct any supported f
exactly. Energy identity, idempotency, residual orthogonality and
best approximation in this finite span are exact; adding modes
cannot increase residual energy. Squared norm is retained exactly
instead of rounding a square root.

JavaScript returns BigInt for scaled fields and exact rational-pair
components; Python native ints, Rust i128, Julia BigInt, Wolfram
integers. The bounded index and limit in JS use safe Numbers.
Use string conversion to serialise BigInt: do not convert a large
scaled integer to Number and expect exact evidence.
Rust's fixed-width path is safe: a crude worst-case bound on one
input/basis dot product is 25×1000×140×2520 < 9×10^9. Each coefficient
is multiplied by at most 9, and projected/residual components have
magnitude <10^14; the squared-energy dot products are <10^33,
well below i128::MAX. No floating normal equations.

## Formal and independent evidence

`lean/AnalysisCertificates.lean` proves the reference reciprocal
minimum, bounded half-geometric search correctness/minimality and
termination, integer ceiling strictness, rational tail inequalities,
accepted candidate tail monotonicity/soundness,
the explicit rational nonuniform witness (and failure of the
quantified uniform condition), endpoint, quadratic difference
bound, positive delta/soundness, arbitrary candidate ratio soundness and correspondence of the exact
ratio algorithm. These are rational/algebraic proofs in Lean Std;
the same ordered-field arguments imply the stated real examples,
but no general real-analysis/Mathlib theorem or arbitrary function
checker is claimed. The integer coefficients and ratio in the ports
are a restricted subset of the rational proof.

`lean/FiniteLegendre.lean` proves the exact Gram formula algorithm,
its bilinear/symmetric algebra, fixed basis orthogonality/norms and
full reconstruction, residual orthogonality, positive-definite
norm squared, finite projection idempotence, Pythagorean identity
and best approximation within the chosen span, monotone residual,
and scaled coefficient/projection/residual/norm bridges. The
integration weights are the exact monomial integral values; the
Lean module does not formalise Lebesgue integration or an
infinite-dimensional Hilbert completion.

`symbolic/analysis_certificates.py` independently derives exact
SymPy fixtures with rational thresholds and polynomial integration
using SymPy's own Legendre polynomials rather than the production
scaled kernel. One hundred fixtures include strict boundary cases,
extreme point/delta bounds, explicit nonuniform witnesses, exact
Gram products and 48 projections across zero/full rank and
extreme coefficient inputs. JS, Python, Rust and Julia consume the
same fixtures and check invariants. Bound-near power witnesses are
checked using exact analytical bounds rather than huge integer
powers; the Lean proof provides the universal inequality.

Validation commands: `npm test`;
`python3 -m unittest discover -s tests -p 'test_*.py'`;
`python3 symbolic/analysis_certificates.py` (optional SymPy, not a
normal test dependency);
`rustc --test rust/analysis_certificates.rs -o /tmp/analysis-test && /tmp/analysis-test`;
`julia --startup-file=no tests/analysis_certificates.jl`;
`lean lean/AnalysisCertificates.lean`; `lean lean/FiniteLegendre.lean`.
Optional `wolframscript -file tests/analysis_certificates.wl` is
supplied but **unrun** due to missing runtime. No GPU/SIMD claim:
this exact degree-four/small-integer proof reference is a tiny
scalar workload; larger batched projection needs separate measured
kernels, not fabricated acceleration.

Remaining: general functions and rational inputs beyond the supported
parameterisation, optimal tolerances, differentiability/interchange
theorems, more convergent/nonuniform families, L¹ and L∞ norms, arbitrary
Gram–Schmidt, Fourier/PDE Hilbert bases, operator spectrum/adjoints and
unbounded domains, verified visual prototypes. The issue set remains
partial; no UI or production publication.
