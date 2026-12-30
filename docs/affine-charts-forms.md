# Exact affine charts and exterior forms

Partial coordinated backend for #55 (manifolds, charts and tensors) and #56 (differential forms). A bounded exact two-dimensional affine plane is the reference geometry, not a generic manifold, sphere atlas, arbitrary tensor library or general Stokes solver. It complements multivariable differentiation/integrals (#104), generic tensor contractions (#121), without importing or assuming either draft. No UI or production activation.

All input vectors are integer arrays in [-16,16] inclusive. Chart matrix J is a flat row-major 2×2 array, det J must be nonzero; b is a length-2 translation. Inputs outside the contract, wrong shapes, singular matrices, noninteger or Boolean components are rejected (Wolfram returns $Failed). Exact integers are returned as language-native integers (JS exact Numbers); inverse/transition/integral rational values are canonical reduced strings with positive denominator and no /1. Wolfram source uses exact Integer/Rational operations. Julia bounds values before Int64 conversion, including unsigned/narrow/BigInt.

## Affine chart geometry and transitions

Chart maps parameter t to ambient position x=Jt+b. In JavaScript import from the geometry package; Python/Rust/Julia names are snake_case and Wolfram PascalCase.

- `affineChartGeometry(J,b,t,v,c)`: det J and orientation sign; image x; inverse J^-1 and inverse offset -J^-1 b; tangent pushforward Jv; ambient covector pullback J^T c; Euclidean induced metric G=J^T J in parameter coordinates. Both pairings c·Jv and (J^T c)·v, both squared norms |Jv|² and v^T Gv, and det G are returned as independent exact computations. The determinant of the metric is (det J)², not signed; orientation information comes from det J.
- `affineChartTransition(A,a,B,b)`: exact rational linear B^-1 A, offset B^-1(a-b), and determinant ratio det A/det B. This describes coordinates in A mapped to coordinates in B on their common full affine plane. It has no domain-clipping or chart-overlap tests for nonlinear manifolds. Returned rational matrices may be outside this integer-input reference contract; not a repeated rational chart-composition API.

Example: J=[0,1,1,0] exchanges x and y, determinant -1, metric I. A nonorthogonal shear J=[1,2,0,1] gives G=[1,2,2,5]; using J^T rather than J on an ambient covector preserves its pairing with the tangent. Inversion rejects exactly singular J, not merely ill-conditioned or a floating tolerance. Lean formalizes matrix composition, exact inverse and roundtrip under det≠0, dual pairing, metric norm/determinant, chart transition correctness/injectivity/composition.

## Affine-polynomial differential forms

Each ambient 1-form a=P dx+Q dy has integer coefficients in order [P0,Px,Py,Q0,Qx,Qy] for affine P=P0+Px x+Py y and analogous Q. `affineExteriorForms(J,b,a,c)` evaluates two such forms. The wedge of a,c is a 2-form with coefficient polynomial in [1,x,y,x²,xy,y²] order, equal to P_a Q_c−Q_a P_c. Pullback first substitutes x=Jt+b and multiplies covector by J^T. The result returns:
- wedge, firstPullback, secondPullback;
- pullbackWedge (substitute wedge coefficient polynomial, multiply det J), and wedgeAfter (wedge pulled-back forms);
- derivative of first form, d a=(Qx−Py) dx∧dy, derivativeAfter, pullbackDerivative=det J*(Qx−Py);
- boundaryIntegral and areaIntegral, independently computed. The boundary is the image of the counterclockwise directed parameter-unit-square vertices (0,0),(1,0),(1,1),(0,1) in that order. It can be clockwise in ambient space for det J<0. The edge integral is exact by the trapezoid formula because the 1-form evaluated on a straight segment tangent is affine. The area integral of the pulled-back constant derivative is det J*(Qx−Py), not |det J| times the coefficient.

Example a=x dy and c=y dx, orientation-reversing J exchanging axes: d a=dx∧dy, pulled-back d a=-dt₁∧dt₂, both directed boundary and area integrals are -1. If a=c, wedge vanishes. Lean formalizes actual affine and quadratic evaluation, multiplication, wedge self-zero, pointwise and coefficient-level pullback wedge naturality, exterior derivative commuting with pullback, d²=0 for an affine scalar, edge reversal, and exact affine-square orientation/Stokes certificate. This does not prove manifold-general Stokes, arbitrary polynomial d², arbitrary dimensions, Hodge star, or metric curvature.

### Output interface order

All ports preserve named fields; Rust uses typed snake_case structs. Its rows() fixture serializer uses canonical strings in the following fixed order (scalar fields are length-one rows):
- Geometry: determinant, orientation, image, inverse, inverseOffset, pushforward, pullback, metric, ambientPairing, chartPairing, ambientNormSquared, chartNormSquared, metricDeterminant.
- Transition: linear, offset, determinant.
- Forms: wedge, firstPullback, secondPullback, pullbackWedge, wedgeAfter, derivative, derivativeAfter, pullbackDerivative, boundaryIntegral, areaIntegral.

Bounded exactness: |det J|≤512, matrix-vector products ≤512, chart position magnitude ≤528, metric components ≤512 and pairings/norms below 2²⁰. Affine substitution has constant magnitude ≤528 and slope ≤512, pulled coefficients ≤16,896. Each quadratic product coefficient is below 2³⁰; combined pulled wedge coefficients below 2³¹, and the independent substitution term sums times |det J| are below 2³². Edge contributions and all reductions are much smaller. Intermediate integers fit exact JS safe integers and signed 64-bit Rust/Julia. No binary floating model or performance claims.

## Independent verification and limitations

`symbolic/affine_forms.py` generates 150 deterministic exact SymPy fixtures (50 per API), with inverse/transition matrix identities, symbolic polynomial substitution and differentiation, coefficient comparisons, and independent symbolic integration of each edge. It validates Python reference output and shared expected rows. The language test suites replay fixtures and input guard cases including singular and unimodular matrices, orientation reversals, exact signed integrals, zero self-wedge, and Julia integer representation extremes. Wolfram test source uses success-true-only process exit (runtime unavailable here). GPU/SIMD are not supplied: these are tiny exact reference kernels; a future batch optimization requires numerical contract or exact parity, actual execution, fallback and benchmarks. General atlas construction, nonlinear Jacobians, higher grades, Hodge star/cochains and curved geometry remain future work.
