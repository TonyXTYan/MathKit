# Exact polynomial jets and oriented coordinate-field integrals

Partial reference backend for #30 (multivariable calculus) and #29 (vector
calculus). It complements the existing [numerical gradient, Jacobian and Hessian
APIs](implicit.md); it neither changes those APIs nor duplicates univariate
floating interpolation. This stage is an exact integer/rational reference for
bounded sparse polynomial fields and simple domains, not all real fields.

## Input and exact output contract

Use 2D or 3D vectors. A scalar polynomial is a list of at most 64 terms;
each term is `[coefficient, ex, ey]` or `[coefficient, ex, ey, ez]` meaning
c × x^ex × y^ey (× z^ez). Coefficients are integers in [−1000,1000]; powers
are nonnegative integers with total degree ≤4. Duplicate terms are permitted
and summed exactly. An empty polynomial is zero. Point, displacement, and
integration coordinates are integers in [−100,100], with matching dimension.
A vector field has exactly d scalar-polynomial component lists (d = 2 or 3).
Invalid dimensions, bounds, noninteger inputs and exponents are refused;
integration bounds must be strictly increasing in active coordinates.
Inputs are not mutated.

Outputs are canonical exact rational strings, e.g. `"0"`, `"-7"`,
`"13/5"`, reduced denominator positive and no `/1`. Jets at integer points
have integer strings. This avoids hidden Float64 rounding and keeps JS,
Rust, Python, Julia and Wolfram result comparisons exact. When rendering a
numeric plot, conversion to floating numbers is an explicit consumer choice.

## Scalar and field jets

The public multivariable jet is deliberately distinct from the univariate
`polynomialJet` (ascending coefficients, scalar argument) API. Python,
Rust and Julia use `multivariable_polynomial_jet`; the Wolfram entry point
is `MultivariablePolynomialJet` in the MathKit Fields context. Its Rust
result type is `MultivariablePolynomialJet`. There is no ambiguous
`polynomialJet` alias in the fields module. The mathematical algorithm
and all result fields are unchanged.

- `multivariablePolynomialJet(terms,point)` computes value, gradient and Hessian.
  Partial differentiation multiplies the coefficient by the selected power
  and decreases that power by one; zero-power terms are dropped. Mixed
  derivatives are applied successively and evaluate exactly. The Hessian
  is symmetric for these polynomials.
- `polynomialDirectional(terms,point,direction)` computes
  derivative = gradient·direction and tangent = f(point)+derivative.
  Direction is the chosen displacement/parameter velocity, **not** an
  automatically normalised unit direction. The tangent prediction is affine,
  not the actual field value at the displaced point.
- `fieldJet(components,point)` returns value vector, Jacobian (output
  components as rows, input coordinates as columns), divergence = trace,
  curl and determinant. In 2D curl is a one-element array containing
  ∂F_y/∂x−∂F_x/∂y (the out-of-plane component); 3D is
  (∂F_z/∂y−∂F_y/∂z, ∂F_x/∂z−∂F_z/∂x, ∂F_y/∂x−∂F_x/∂y).
  Determinant is signed local linear area/volume factor; it is not a
  global injectivity test.

```js
import { multivariablePolynomialJet, polynomialDirectional, fieldJet } from '@tonyxtyan/mathkit/analysis';
const saddle = [[1,2,0],[-1,0,2]]; // x²−y²
multivariablePolynomialJet(saddle,[0,0]);
// value="0", gradient=["0","0"], Hessian=[["2","0"],["0","-2"]]
// Stationarity alone does not imply extremum.
polynomialDirectional(saddle,[1,2],[3,-1]); // derivative="10", tangent="7"
fieldJet([[[-1,0,1]],[[1,1,0]]],[2,3]); // rotation, div=0, curl=["2"]
```

## Exact moment integration and orientation

`polynomialBoxIntegral(terms,lower,upper)` integrates the scalar over an
axis-aligned 2D or 3D box. For one coordinate, moment of x^e is
(b^(e+1)−a^(e+1))/(e+1). Tensor products give all monomial integrals;
fixed coordinates contribute a point-evaluation power. Since e≤4,
LCM(1,...,5)=60. Internally all 1/2/3-dimensional results are integer
numerators at a **common denominator 60³ = 216000**: an integrated coordinate
has scaled moment (b^(e+1)−a^(e+1)) × 60/(e+1), and each inactive
dimension supplies a compensating 60 factor (plus a third padding factor
for 2D). Summation is exact, with fraction reduction once at output.
This is exact polynomial integration, not numerical quadrature.

### Green rectangle

`rectangleTheorems(components,lower,upper,orientation=1)` for F=(P,Q),
orientation +1 traverses the boundary CCW:
bottom (+x), right (+y), top (−x), left (−y). It independently evaluates:

- circulationEdges = [∫bottom P dx, ∫right Q dy, −∫top P dx,
  −∫left Q dy]; their sum is circulation;
- curlIntegral = ∫area (∂Q/∂x−∂P/∂y) dA;
- fluxEdges = [−∫bottom Q dx, ∫right P dy, ∫top Q dx,
  −∫left P dy]; their sum is outward flux;
- divergenceIntegral = ∫area (∂P/∂x+∂Q/∂y) dA.

These values agree exactly for the supported fields and geometry. Orientation
−1 reverses the directed line, face normals, and both corresponding signed
interior integrals; it does not change the unsigned geometric area or the
underlying field. Reversed lower/upper bounds are refused; use orientation.

### Box divergence and coordinate-plane Stokes

`boxTheorem(components,lower,upper,orientation=1)` integrates the 3D
outward normal field on the six faces in order −x,+x,−y,+y,−z,+z
(`faceFlux` and total `flux`); independently evaluates
`divergenceIntegral` over the volume. Orientation −1 changes all signed
flux and volume-certificate values to their negatives, representing inward
normal convention rather than a negative unsigned volume.

`stokesRectangle(components,axis,fixed,lower2,upper2,orientation=1)`
uses zero-based normal axis k=0,1,2, with tangent axes i=(k+1)%3,
j=(k+2)%3. The two lower/upper bounds correspond to (i,j), and fixed is
coordinate k. Thus +x uses (y,z), +y uses (z,x), +z uses (x,y).
Boundary orientation is the same CCW order in tangent coordinates as
above, outward relative to normal +k. Returns circulation, curlIntegral
and circulationEdges; the latter interior integral is the k component
of curl over the surface. Orientation −1 reverses both boundary and
normal signs. Nonplanar surfaces and curved paths are outside this API.

```js
import { rectangleTheorems, boxTheorem, stokesRectangle } from '@tonyxtyan/mathkit/analysis';
rectangleTheorems([[[-1,0,1]],[[1,1,0]]],[0,0],[2,3]); // circulation=12, flux=0
const F=[[],[[-1,0,0,1]],[[1,0,1,0]]]; // (0,-z,y)
stokesRectangle(F,0,2,[0,0],[2,3]); // curl x component=2, circulation=12
boxTheorem(F,[-1,-1,-1],[1,1,1]); // divergence=0, flux=0
```

Python/Rust/Julia snake_case equivalents in `python/fields.py`,
`rust/fields.rs`, `julia/fields.jl`. Rust uses bounded integer vectors and
explicit orientation; its RectResult groups circulation/curl/edge fields in
the `stokes` member and uses snake_case names. Julia normal axis remains
zero-based by contract, not Julia's native indexing. Optional Wolfram CamelCase
functions in `wolfram/Fields.wl` return associations or exact strings.

## Evidence, capacity and proof boundaries

The [SymPy independent generator](../symbolic/fields.py) differentiates
actual symbolic polynomials and computes Jacobian determinant independently.
For line integrals it parameterises each boundary as r(t)=a+t(b−a)
on t∈[0,1], integrates F(r(t))·r'(t) and planar normal counterpart, not the
ports' fixed-coordinate tensor moment implementation. For volume, surface
and face integrals it directly uses SymPy's exact analytic integration.
The 65 shared deterministic fixtures cover zero and constant polynomials,
mixed/duplicate terms, directional derivatives,
rotational/radial fields, orientation, fractional moments, all three Stokes
normal axes, seeded sparse examples and extreme validated i128 determinants.
All four executable ports compare every field as an exact string (zero
tolerance); separate tests cover the stationary saddle and domain guards. JS/Python additionally compare the existing finite-difference
gradient/Hessian against exact jets on a representative polynomial (absolute
tolerances 10⁻⁶ and 10⁻⁵); this is a local regression, not a generic finite
difference error claim.

Rust uses signed i128, not unbounded integers. All validated inputs fit:
a first derivative is bounded in magnitude by D=64×1000×4×100³,
so a 3×3 determinant and its cofactor intermediates are bounded by
6D³ < 2¹²⁷. Second derivatives and directional products are smaller.
For scaled integrals with up to three active axes, an individual term bound
is |c| × 2³ × 60³ × 100^(degree+3); with |c|≤4000 after one differentiation,
64 terms and sum of up to three derivative contributions, the conservative
bound 3×64×4000×8×216000×100⁷ < 2¹²⁷ also bounds all face sums. This is
domain reasoning plus exact capacity inequalities and an extreme test,
not a proof of generated machine code. Other ports use arbitrary-precision
exact integer/rational arithmetic. Complexity is linear in term count for
fixed dimension/degree; there are no tolerance or conditioning thresholds in
this exact model. General real-input numerical evaluation/conditioning is
separate.

[Lean](../lean/Fields.lean) proves exact sparse monomial partial derivative
and finite coordinate difference factors, their diagonal derivative, actual
directional polynomial finite factor and gradient/Jacobian action,
mixed-partial symmetry, filtered-zero derivative equivalence, curl-grad and
div-curl cancellation, affine chain identity, a stationary saddle
counterexample, exact one-dimensional polynomial moments and 60³ tensor
scaling, termwise face fundamental identities and their finite list sums,
oriented Green circulation/flux, coordinate Stokes and box divergence
identities (with cyclic relabelling for other planes), orientation reversal
and fixed-width capacity inequalities. Exact field assumptions are
characteristic zero where denominators are used. Two-dimensional terms
embed with zero z exponent. These are exact polynomial/coordinate-domain
certificates, not a full analytic proof of general Green/Stokes/divergence
theorems, nonsmooth or singular fields, arbitrary coordinate transforms,
floating error or machine implementation equivalence.

This small exact-rational, bounded-polynomial reference is not a GPU/SIMD
kernel. A numerical grid evaluator for surface and vector-field rendering
is a genuinely suitable acceleration milestone and requires measured CPU/GPU
parity, fallback and benchmarks; nothing is fabricated or claimed here.
Arbitrary real and singular fields, curved boundaries/surfaces, nonlinear
coordinate transformations, adaptive quadrature, constrained optimisation
and UI remain later stages. No lab or Pages changes.

## Reproduce

```sh
npm test
python3 -m unittest discover -s tests -p 'test_*.py'
python3 symbolic/fields.py
rustc --test rust/fields.rs -o /tmp/mathkit-fields && /tmp/mathkit-fields
julia --startup-file=no tests/fields.jl
lean lean/Fields.lean
# Optional licensed runtime:
wolframscript -file tests/fields.wl
```

Local runtimes Node 24.24.0, Python 3.12.16/SymPy 1.14.0, Rust 1.101.0,
Julia 1.11.7, Lean 4.36.0 (existing pinned mathematical-physics toolchain).
Wolfram port and test runner supplied but unrun because runtime unavailable.
No dependency pins or build architecture changed.

Full local suites passed: Node 73, Python 36, Rust 31, Julia 439 assertions.
All nine Lean modules compiled and all 59 new theorem axiom checks used
only standard Lean axioms or none, no sorryAx. Wolfram source and test
runner received a delimiter inspection only, not execution.
