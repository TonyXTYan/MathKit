# Unilateral Laplace and causal Green/Volterra response

Partial reference backend for #37 (Laplace transforms) and #48
(Green functions and integral equations). Not a general inverse
Laplace transformer, arbitrary ODE/PDE, Fredholm solver or UI.
No dependency on other staged branches.

## Transform pairs and ROC

The unilateral convention is L{f}(s)=integral from 0 to infinity
of exp(−st) f(t) dt, s=σ+iω. This is not the bilateral transform
or a finite-window FFT. Real growth rate a∈[-50,50], real and
imaginary s components each in [-1000,1000]; all finite.
The numerical evaluator requires the strict ROC σ>a, even when
the sine with zero frequency is identically zero. No analytic
continuation outside the actual integral domain is implied.

```js
import { laplaceExponentialPolynomial, laplaceOscillation, laplaceTransformInfo }
  from '@tonyxtyan/mathkit/analysis';
laplaceExponentialPolynomial(-2, 1, 0, 0); // [1/4, 0]
laplaceOscillation('cos', -2, 3, 0, 0);  // [2/13, 0]
laplaceTransformInfo('poly', -2, 1).poles; // [{point:[-2,0],order:2}]
```

With z=s−a:
- t^k exp(a t), integer 0≤k≤8: k! / z^(k+1), pole a of order k+1.
- exp(a t) cos(νt): z/(z²+ν²), conjugate simple poles a±iν.
- exp(a t) sin(νt): ν/(z²+ν²), real ν∈[-50,50].
  ν=0 cosine has a single simple pole, sine is identically zero
  (entire-plane ROC, no poles). The descriptor explicitly shows
  the entire-plane case and the evaluator's conservative σ>a guard.

Complex output is [real,imaginary] (tuple in Python/Rust/Julia).
The polynomial evaluator starts with reciprocal z and multiplies
by it and j for j=1,...,k; no factorial overflow. For the oscillator, retain the factored squared-magnitude denominator
D = (d²+(ω−ν)²)(d²+(ω+ν)²), where d=σ−a. Evaluate signed components
directly:

    Re cos = d(d²+ω²+ν²)/D
    Im cos = ω(ν²−d²−ω²)/D
    Re sin = ν(d²+ν²−ω²)/D
    Im sin = −2ν d ω/D.

The squared numerators use scaled TwoSum/product expansions of the
stored input (including the low part of d) before division and unscaling;
this preserves resolvable small signed quadratures that can disappear
in an intermediate product of complex reciprocals. The scale is 2¹⁰⁰
per input; multiply/divide order avoids premature underflow of a small
numerator. JS/Python use Dekker products, Rust/Julia fused multiply-add
residuals; Wolfram source uses exact stored-number rational algebra. Zero-frequency
sine is exact zero, with no denominator evaluated. Every nonzero
evaluated pole reciprocal requires separation ≥10^−12 in complex
magnitude; below this declared numerical limit, throw/fail rather
than silently overflow. The native guard uses a machine hypot; the
unrun Wolfram source checks squared stored-number separation and exact
stored-number ROC/zero comparisons (boundary decisions may differ
within rounding of a non-axis pole distance). This is a numerical guard, not a shift of
the mathematical ROC. With the bounded rates, s and k, reciprocal
magnitudes and intermediate products remain finite; scaled product correction is not a proof of all machine-rounding
behavior, especially in the repeated polynomial recurrence or below
representable output range; no universal component-wise relative
error promise.

## Causal kernels and repeated rates

`causalGreen(a,t,tau=0)` is the exact first-order retarded kernel
G(t,τ)=H(t−τ)exp(a(t−τ)), with H(0)=1 as its right-limit value.
Inputs t,τ in [-10,10]; a positive causal lag exceeding 10 is
outside the reference domain (the lag upper-bound comparison retains
the low subtraction term). Before the source it is zero.
The exponential kernel decays for a<0, is constant for a=0 and
grows for a>0; at the source it is one. This is the Green kernel
for y'−a y=f with initial-value, not a spatial boundary-value
Green function.

`exponentialConvolution(a,b,t)` convolves H exp(a t) with
H exp(b t), returning zero for t≤0, t in [-10,10].
For t>0,

    C(a,b,t) = (exp(b t)−exp(a t))/(b−a) if a≠b,
             = t exp(a t) if a=b.

Rather than subtract two huge near-equal exponentials, the
numerical evaluator uses the symmetric equivalent

    C = t exp(max(a,b) t) exprel(−|a−b|t),
    exprel(z) = (exp(z)−1)/z, exprel(0)=1.

At |z|≤10^−4 use 1+z/2+z²/6+z³/24+z⁴/120 in Horner form;
the first omitted term bounds the alternating Taylor truncation
by 10^−20/720≈1.389×10^−23 (for the exact negative z).
For larger negative z use expm1(z)/z (Wolfram uses equivalent
2 exp(z/2)sinh(z/2)/z within bounded argument). This avoids both
near-equal exponential cancellation and a large positive
exprel overflow. The analytical truncation bound is distinct
from floating-point operation/libm error; the tests compare
high precision references rather than asserting a proved FP
error bound.

`firstOrderResponse(a,b,y0,t)` solves y'=a y+exp(b t) for t≥0
and initial y(0)=y0 (|y0|≤10^6). At repeated rates the exact factor is
(y0+t) exp(a t); for |(b−a)t|≤1/2 use

    exp(a t) [(y0+t)+t(exprel((b−a)t)−1)].

Evaluate exprel−1 directly with 16 Taylor terms (last is z^16/17!),
so nearly coincident rates do not erase the correction. For a>b and
(a−b)t>1/2, instead use

    [(1+(a−b)y0) exp(a t)−exp(b t)]/(a−b).

The scaled coefficient 1+(a−b)y0 is formed from the exact-transform
products of stored a,b,y0 separately, retaining low cancellation
terms even when the dominant exponential is removed. The remaining
branch uses the stable convolution. True solution zero crossings and
uncertain floating exponentials still limit relative precision; no
global conditioning/roundoff guarantee is asserted.

## Volterra second kind, analytic and discrete

For a,b,λ∈[-20,20] and t∈[0,10],

    y(t) = exp(b t) + λ integral_0^t exp(a(t−u)) y(u) du
         = exp(b t) + λ C(a+λ,b,t).

The auxiliary z=C(a+λ,b,t) satisfies z'=a z+y, z(0)=0,
which proves via the first-order Green kernel that it is the
integral term. When b>a+λ, an algebraically equivalent branch
y=exp((a+λ)t)+(b−a)C(a+λ,b,t) avoids subtracting the dominant
exponential when its coefficient vanishes. In particular b=a
gives y=exp((a+λ)t): examples include a=b=20, λ=−20 at t=10
where direct binary64 subtraction of terms ~exp(200) can
lose the entire answer 1; the stable branch evaluates 1.
For |(a+λ−b)t|≤1/2, compute the repeated/near-repeated factor

    exp(b t) [(1+λ t)+λ t(exprel((a+λ−b)t)−1)]

with the retained low part of 1+λt and the compensated rate difference
a+λ−b. For exact repeated rates it reduces to the exponential times the
accurately evaluated linear multiplier. This does not eliminate all
cancellation at genuine zeros.

`volterraExponentialGrid(a,b,lambda,T,steps)` computes the explicit
left-rectangle discrete Volterra problem on uniform t_i=i h, h=T/steps
(T∈[10^−10,10], steps integer 1..4096), rather than resampling
the analytic formula:

    f_i=exp(b t_i), r=exp(a h)
    z_i=h sum_{j<i} r^(i−j) y_j
    y_i=f_i+λ z_i,
    z_0=0,
    z_{i+1}=q z_i + (r h) f_i, q=r(1+λ h).

The O(steps) evaluator also propagates the algebraically equivalent
discrete recurrence

    y_0=1, y_{i+1}=q y_i + r f_i expm1((b−a)h).

This follows by eliminating z from the left-rectangle system, not by
substituting the continuous solution. For b=a use the homogeneous
recurrence; λ=0 returns f. Otherwise use the direct y_i=f_i+λ z_i
when it retains at least a quarter of the sum of term magnitudes,
and the complementary recurrence when direct evaluation cancels.
This avoids subtracting terms of order exp(200) to recover a tiny
contracting discrete response. Compute the multiplier's 1+λh as
(steps+λT)/steps with the retained product residual for the stored
inputs, then multiply by r. The returned h and exponential evaluations
are still machine approximations. Returned times, values, auxiliary z,
step, homogeneous multiplier q and contractive flag |q|<1 have the same
mathematical interpretation; in finite precision, recomputing y from
rounded z and f can lose the accurate returned value during cancellation.
This machine-computed flag assesses perturbations of the discrete homogeneous
recurrence, not accuracy of quadrature or physical stability of
the forced solution. A large negative λ can make an explicit
step unstable despite a decaying analytic homogeneous response.
Left rectangle has first-order convergence in this smooth test
family; tests compare direct O(N²) summation at small N and
refinement to N=4096 against the exact continuous solution. For
(a,b,λ)=(-1,0,0.5), T=1, the absolute endpoint errors at N=32,64,128,4096
are 0.00977596, 0.00492539, 0.00247215, 0.0000775427, respectively.
This is measured convergence for that test, not a global proof.

## Formal evidence and limitations

`lean/LaplaceResponse.lean` provides the actual exact rational
complex-pair reciprocal/product/scale and polynomial factorial
recurrence, ROC/denominator guards, oscillator factor and
transform identities; Taylor finite polynomial identity and
conditional exact remainder arithmetic; the divided-difference,
symmetry/repeated branch and stable factor equalities conditional
on exponential addition law, Volterra branch/derivative algebra
and scalar transform resolvent equation under nonzero
denominators. The independent symbolic integration, convolution
and ROC checks/reference are supplied by SymPy; Lean Std does
not formalise improper real/complex integration or real exp/libm.
It does not claim verified binary64 error or a general transform
inversion theorem.

Lean also proves that the actual finite one-pass discrete
recurrence equals the independent weighted causal sum and
uniquely solves the left-rectangle system; exact homogeneous
perturbation q^n, conditional |q|≤ρ contraction bound, and bounded
additive forcing defect propagation (when ρ<1 and every defect
≤D and initial error≤D/(1−ρ), the error stays ≤D/(1−ρ)).
The corrective exact identities additionally prove the repeated and
dominant first-order factors, first-order and Volterra correction
identities, signed oscillatory numerators and factored norm, and
equivalence of the complementary recurrence plus the exponential
forcing identity under the stated exponential addition law. These
conditions are stated hypotheses, not a proven platform-roundoff or
general quadrature error estimate.

## Validation

- `npm test`; `python3 -m unittest discover -s tests -p 'test_*.py'`
- `rustc --test rust/laplace_response.rs -o /tmp/laplace-test && /tmp/laplace-test`
- `julia --startup-file=no tests/laplace_response.jl`
- `python3 symbolic/laplace_response.py` (optional SymPy/mpmath).
  Independent symbolic Laplace transform pairs and ROC,
  exponential convolution integration and derivative checks;
  96 high-precision fixtures including exact binary input
  rationals for complex near-pole values, 260-digit divided
  differences/direct quadrature and independent direct O(N²)
  grid sums. Complex errors bounded in tests against reference
  magnitude, real analytical error against contributing-term
  scale, grid against max(1,reference magnitude), tolerance
  5×10^−12 (plus smallest subnormal allowance).
  Both analytic and discrete response validated, not just
  duplicated formulas. Strict additional 500-digit references for the
  removed dominant exponential, adjacent initial values, near-repeated
  response/linear multipliers, the original exact discrete N=128/512/4096
  contracting or unstable large-term case, near-zero q, negative q,
  and signed amplified subnormal frequency exercise errors relative
  to the resolved answer (not the huge cancelling input terms).
  The discrete independent reference uses the finite geometric sum;
  also validated directly by the original O(N²) left rectangle at N=128. JS/Python/Julia compare existing RK4
  integrator to the independent analytic Volterra solution.
- `lean lean/LaplaceResponse.lean`
- Optional `wolframscript -file tests/laplace_response.wl` —
  source/tests supplied, runtime missing and **unrun**.

Corrected full local suites passed: Node 74, Python 37, Rust 32,
Julia 1619 assertions, all nine Lean modules, 61 named theorem axiom
checks (51 original plus ten corrective identities), no sorryAx.
Independent additional 250 broad analytic/transform cases had
ordinary relative/norm errors below 2.71×10⁻¹⁴; 160 mixed-grid endpoints
in JS/Python checked against the high-precision discrete geometric sum
had worst normalized value/auxiliary error below 7.50×10⁻¹³.
For 920 signed oscillator cases (1,669 normal nonzero components),
JS/Python maximum component-relative errors were 7.78×10⁻¹⁶ and
5.56×10⁻¹⁶ respectively. One rounded-zero near subnormal tie differed
by one smallest subnormal; no exact rounding claim.

GPU/SIMD not appropriate for these bounded scalar analytic or
sequential recurrence references. Large batched integral
equations need separate parallel algorithms, measured GPU
fallback and real parity, not claimed here. Remaining scope:
arbitrary signals, poles/zeros for general transfer functions,
bilateral transforms, general inverse transform and numerical
Bromwich contour, arbitrary Fredholm/Volterra/PDE kernels and
boundary conditions, broader formal analytic convergence/error
and interactive visual/accessibility work. No production Pages.
