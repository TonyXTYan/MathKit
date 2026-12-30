# Complex maps and Laurent contour integration

Partial backend stages of #19 (contour integration and residues) and #20
(complex functions and conformal maps). These provide reusable scalar reference
calculations for future visualisation, not the complete labs.

## Complex scalar domain and conventions

A point is z=x+iy, using the same `{x,y}` convention as the JS Fourier
backend; Python, Rust and Julia use pairs, Wolfram Language lists.
Public point inputs are finite real components of magnitude ≤10¹⁰⁰. Wolfram checks explicit magnitude bounds against exact stored values before and after machine conversion, preserving exact input comparisons rather than admitting adjacent out-of-range machine values through approximate inequalities.
Exact integer geometry has a separate, tighter domain below. Non-finite
arithmetic, zero divisors and invalid domains throw/return errors. Computed
results may exceed the public input bound; a later public call can reject
such a result. Floating cancellation/underflow can still occur; this is
not a correctly-rounded arbitrary-scale complex library.

- `complexAdd`, `complexMultiply`, `complexDivide` implement scalar
  complex arithmetic. Division scales the denominator, then uses its
  normalised coordinates to avoid squaring potentially subnormal or huge
  values. A further scaled-numerator fallback is used if direct division
  by the scale overflows. Finite dynamic-range inputs do not guarantee a
  representable quotient. Pure-axis denominators use direct scalar division,
  preserving representable tiny outputs. Mixed denominators conservatively
  reject nonzero normalized components or products that fall in the subnormal
  range (including rounding to zero), rather than silently erase a component.
  This intentionally rejects some representable mixed quotients; e.g. the
  exact minimum-subnormal result of (MIN+i MIN)/(1+i) is rejected. Dividing
  (MIN+i MIN) by itself and pure-axis subnormal quotients remain valid.
- `complexBranch` returns `zero`, `cut` or `regular` for the principal
  log/sqrt domain: zero distinguished, negative real axis marked cut.
  `complexLog` evaluates ln|z|+i arg z with arg in (−π,π], including the
  upper-side +π value on the cut even when the imaginary component is −0.
  It rejects zero. `complexSqrt` gives the principal square root with
  nonnegative real part, positive imaginary part on the negative real
  axis, and zero at zero. A scaled modulus avoids loss from forming x²+y²
  for small inputs. These values on the cut are not an analytic extension
  through it; a path crossing it must be marked invalid for that branch.
  `complexExp` computes eˣ(cos y+i sin y), restricting |x|≤700 and |y|≤10⁶. Wolfram checks these bounds before and after conversion too; adjacent machine values on either side and exact values just outside are included in its source fixtures.
  No analytic continuation, arbitrary powers or Riemann sheets are implied.
- `complexPolynomial(coefficients,z)`: 1–33 complex coefficients in ascending
  powers, simultaneous Horner value and formal derivative. `complexRational`
  evaluates two such polynomials, differentiating their quotient, rejecting
  zero denominator even for an algebraically removable singularity.
  `mobiusMap(a,b,c,d,z)`: (az+b)/(cz+d), derivative (ad−bc)/(cz+d)².
  Rejects a computed zero determinant or denominator. A nearly degenerate
  floating map can be unreliable; this is not an exact nonzero certificate
  for arbitrary real inputs. Away from noncritical holomorphic points the
  derivative acts by local orientation-preserving rotation/scaling. Complex
  map results have `value` and `derivative`.

```js
import { complexLog, complexPolynomial, mobiusMap } from '@tonyxtyan/mathkit/analysis';
const p = (x,y) => ({x,y});
complexLog(p(-1,0)); // x=0, y=pi; point is on the principal cut
complexPolynomial([p(1,0),p(0,0),p(1,0)],p(2,1)); // z²+1 and 2z
mobiusMap(p(0,0),p(1,0),p(1,0),p(0,0),p(2,1)); // 1/z
```

## Polygon winding and principal cut

Polygons have 2–256 vertices with **integer** x and y in [−10⁶,10⁶].
The final edge closes to the first vertex implicitly; a repeated endpoint
or zero-length edge is allowed. Pole coordinates have the same bounds.
Self-crossing polygons and repeated traversals are intentional: winding is
a signed integer, not a Boolean inside/outside flag. A two-point contour
traverses the segment and returns.

`windingNumber(vertices,pole)` uses an oriented half-open ray crossing:
for edge a→b, cross=(bₓ−aₓ)(pᵧ−aᵧ)−(bᵧ−aᵧ)(pₓ−aₓ).
Add 1 for aᵧ≤pᵧ<bᵧ with cross>0, subtract 1 for bᵧ≤pᵧ<aᵧ with cross<0.
A zero cross with the pole in the closed endpoint bounding box is invalid,
including a coincident vertex. This avoids a numerical angle-rounding
classification. Coordinate differences are bounded by 2×10⁶, products by
4×10¹², and cross/dot sums by 8×10¹² < 2⁵³, so integer geometry is exact in
JS doubles and well within signed i64. Checked integer ports follow the
same domain. No arbitrary floating-point polygon classification is claimed.

`contourHitsCut(vertices)` detects intersection with x≤0,y=0, including
the origin or endpoint on the cut. For strict opposite-side edges it
classifies the real-axis intercept (aₓbᵧ−bₓaᵧ)/(bᵧ−aᵧ) by exact integer
signs, avoiding division near the cut. Rational integrands below have no
log/sqrt branch cut; this separate guard is for future principal-branch
path evaluations.

## Laurent contour reference

`laurentContourIntegral(vertices,terms,subdivisions=64)` uses finite terms
r/(z−p)^m, 1≤m≤4, 1–16 terms. Each pole is an exact integer point, residue is
a bounded complex point, order is an integer. Multiple terms at the same
pole are allowed. Terms with identical pole and order are grouped *after*
all listed poles are checked. Finite binary64 components are accumulated with
error-free FastTwoSum expansions (Wolfram source uses exact stored-machine
rationals, decomposed into machine pieces). Nonoverlapping pieces are retained
rather than rounding a grouped coefficient before evaluation; the exact sum
of these pieces is the original coefficient. Residue prediction likewise
accumulates expanded real and imaginary contributions, including repeated
addition for the integer winding weights. This removes order-dependent loss
of an order-one residual from e.g. [10^100,1,-10^100]. The final floating
value, integrand products and divisions are still not generally correctly
rounded, especially for cancellation *across different* poles/orders. Any listed pole on the contour is rejected before
numerical integration even if its coefficient is zero: this conservative
guard never assumes algebraic cancellation. This models isolated finite
Laurent terms, not a general rational factorisation, branch-cut integral
or root finder. Only m=1 contributes to the Laurent residue.

Each straight edge a→b uses the composite midpoint rule for
g(t)=(b−a) f(a+t(b−a)), 0≤t≤1. Evaluate with n and 2n panels per edge
and expanded real/imaginary sums, n∈[1,2048] with total evaluations
3n × vertices ≤32768. Returns:

- fine `integral`, analytic `prediction` = 2πi Σ winding(p) r for order-1
  terms, the per-term `windings` and number of integrand `evaluations`;
- `minDistance`, minimum distance from any listed pole to the contour.
  Endpoint projection tests use exact integer dot products; an interior
  perpendicular distance uses absolute cross divided by edge length;
- `errorEstimate` = |fine−coarse|/3, a Richardson diagnostic for the
  nominal second-order method, **not** a guaranteed bound. If both
  meshes miss a narrow near-pole variation this estimate can be misleading;
- `truncationBound`, a mathematical upper bound on the exact-arithmetic
  fine-rule truncation error, evaluated approximately in Float64. For term
  j let δⱼ>0 be its minimum pole distance, mⱼ its order, rⱼ its coefficient.
  For the coalesced equivalent expression, treat every retained coefficient
  piece as a term (the triangle inequality bounds their total modulus).
  Then |f''| ≤ Σ |rⱼ|mⱼ(mⱼ+1)/δⱼ^(mⱼ+2). Along edge of length ℓ,
  |g''| ≤ ℓ³ times this bound. The ordinary composite midpoint bound is
  max|g''|/(24(2n)²), obtained by integrating the second-order Taylor
  remainder on each panel. Summing edge bounds proves
  B=(Σℓ³)(Σ |rⱼ|mⱼ(mⱼ+1)/δⱼ^(mⱼ+2))/(24(2n)²).
  This is a discretisation bound for the exact specified smooth rational
  integrand on pole-free edges. The computed number is **not** directed
  rounded, and does not bound floating error. It can legitimately become
  huge close to a pole. No tolerance-driven adaptive solver is claimed.

```js
import { windingNumber, contourHitsCut, laurentContourIntegral } from '@tonyxtyan/mathkit/analysis';
const p=(x,y)=>({x,y});
const square=[p(-2,-2),p(2,-2),p(2,2),p(-2,2)];
windingNumber(square,p(0,0)); // +1
contourHitsCut(square); // true, relevant to principal log/sqrt only
laurentContourIntegral(square,[{pole:p(0,0),residue:p(1,0),order:1}],32);
// prediction = 2*pi*i; minimum distance 2
```

Python/Rust/Julia use snake_case calls in `python/complex_maps.py`,
`rust/complex_maps.rs`, `julia/complex_maps.jl`; the Rust LaurentTerm struct
has pole, residue and order, integer geometry pairs use i64. Python/Julia
use (pole,residue,order) tuples. Rust requires explicit subdivisions and
uses snake_case result fields. Wolfram CamelCase functions are in
`wolfram/ComplexMaps.wl` (term lists and association results); optional
runtime is not needed to build the kit.

## Evidence and proof boundaries

[SymPy](../symbolic/complex_maps.py) evaluates symbolic map values and
derivatives, independent argument sums around rational polygon edges,
symbolic geometry intersection/distance and exact rational complex midpoint
sums. The 87 deterministic cases include both signs of the branch cut,
rational/Möbius singularities, degree zero, winding 0, ±1, +2, crossings and
repeated vertices, multiple and higher-order poles, and a near-edge integer
pole at distance ≈7.1×10⁻⁷. The four executed computational ports agree
with the independent fixtures to 2×10⁻¹¹ × max(1,|reference|); integer values
are exact. Additional tests check subnormal log/sqrt and a 400-order dynamic
range division component, inverse relations off cut, numerical derivative,
angle scaling, orientation, an observed factor-of-four midpoint refinement,
the analytical truncation bound and explicit invalid-input guards. New exact
  cancellation cases cover both orientations, three permutations of real
  residues at scales 10^16 and 10^100, an imaginary residual, order-2 residual
  and all-zero aggregate; exact predictions and midpoint sums are compared.
  The mixed-division subnormal rejection guards are tested separately.

[Lean](../lean/ComplexMaps.lean) supplies exact algebra: complex
multiplication/division/scale, both guarded sqrt reconstruction formulas,
norm/area/dot and local angle ratios, Möbius finite difference/inverse/quotient
derivative, actual Horner value and diagonal divided-difference derivative,
quadratic midpoint panel/composite error and refinement under characteristic
zero. The executable checked integer ray-crossing and implicit closed-edge
construction prove edge-count termination, invalid-on-edge detection, local
reversal, accumulation, checked reversal and concrete winding 0, ±1, +2
fixtures. Cut intersection algebra, exact signed rational division
classification, projection-distance identity and finite Laurent residue
coefficient identities are formalised, plus exact same-pole grouping,
integer-weight distribution (over the field) and cancellation identities.
The FastTwoSum floating implementation is not certified by these identities. The correspondence of ray crossings
to the general topological winding/analytic residue theorem, full analytic
branch holomorphicity, arbitrary smooth-function midpoint error theorem and
machine floating arithmetic are **not** formally certified here; the stated
smoothness bound is derived analytically and tested separately, not inferred
from Lean. No Mathlib/PhysLib dependency or toolchain pin added.

Scalar checked maps, exact branching geometry (O(vertices × terms) for the
pole checks), and bounded reference midpoint loops are not new GPU/SIMD
kernels. Full domain-colouring grids and large batched contour evaluations
are suitable accelerated workloads, but no acceleration or performance
claims are made in this stage. Arbitrary real polygon robustness, adaptive
integration, root/factorisation and Cauchy/argument principle exercises,
analytic continuation/multisheet surfaces, general conformal grid UI and
GPU/SIMD remain subsequent milestones. No lab or Pages changes.

## Reproduce

```sh
npm test
python3 -m unittest discover -s tests -p 'test_*.py'
python3 symbolic/complex_maps.py
rustc --test rust/complex_maps.rs -o /tmp/mathkit-complex && /tmp/mathkit-complex
julia --startup-file=no tests/complex_maps.jl
lean lean/ComplexMaps.lean
# Optional licensed runtime:
wolframscript -file tests/complex_maps.wl
```

Local runtimes: Node 24.24.0, Python 3.12.16/SymPy 1.14.0, Rust 1.101.0,
Julia 1.11.7 and Lean 4.36.0 (existing pinned mathematical-physics toolchain).
Wolfram port and tests are present but unrun because runtime unavailable.

Full local suites passed: Node 74, Python 37, Rust 32, Julia 554 assertions.
All nine Lean modules compiled and all 56 new theorem axiom checks used
only standard Lean axioms or none, with no sorryAx. The optional Wolfram
source and test runner passed only a delimiter inspection, not execution.
