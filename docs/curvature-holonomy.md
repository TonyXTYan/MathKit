# Exact warped metrics and U(1) holonomy

Partial grouped backend for #54 (connections/curvature) and #60 (bundles/gauge connections). A bounded exact curved-metric family and finite affine U(1) phase reference, distinct from affine chart/form transformations (#124). No unmerged dependency, no generic tensor or manifold solver, no production UI.

## Domain and representation

Numerical inputs are exact integers. A common coordinate scale `s=1..16` means coordinate numerator n denotes n/s, with -16s≤n≤16s. Paths contain 2..33 vertices (1..32 straight segments); each point is a two-component coordinate numerator array. An explicitly repeated final point equal to the first makes a loop; no implicit closing segment. Zero-length edges, point paths made of duplicate vertices, repeated traversals and self-intersections are allowed (signed/algebraic area, not area of the union). Every coefficient is an integer in [-16,16]. Invalid shapes, unsafe/noninteger or Boolean inputs, out-of-bounds numbers and singular/nonpositive warp domains are rejected; Wolfram returns $Failed. Rust uses typed i64 inputs, Julia checks integer types before exact Int64 conversion (including UInt, BigInt and typemin). All exact rational outputs are reduced signed strings with positive denominator and no /1; open-path area and flux are null/None/nothing. No floating-point or approximation of a unitary phase is performed, so no FP tolerance or relative error statement is needed. Unwrapped angles are in radians.

## Explicit quadratic warped metric

`warpedMetric(f,n,s)` evaluates the Riemannian metric ds²=dx²+f(x)²dy², f(x)=c0+c1 x+c2 x² at x=n/s. Require f>0. A path requires positivity throughout its full x interval, not just vertices. Check endpoint values and, for an upward quadratic whose vertex lies in the interval, require 4c2c0−c1²>0. For linear/concave cases positive endpoints suffice. For a convex quadratic with vertex outside the interval the nearer endpoint is the minimum. This detects an interior zero even when both endpoints are positive.

The implementation uses W=c0 s²+c1 n s+c2 n², D=c1 s+2c2 n, E=2c2; f=W/s² and f'=D/s. These integer numerators avoid any loss near singular boundaries. Metric is row-major [1,0,0,f²]; inverse metric [1,0,0,1/f²]. Christoffel convention is Γ^i_jk; the flat array visits i,j,k in order x,y (8 entries): Γ^x_yy=−f f', Γ^y_xy=Γ^y_yx=f'/f, all others zero.

Curvature convention R^i_jkl=∂kΓ^i_lj−∂lΓ^i_kj+Γ^i_kmΓ^m_lj−Γ^i_lmΓ^m_kj. The returned covariant R_xyxy=−f f'', Ricci matrix diag(−f''/f,−f f''), Gaussian K=−f''/f, scalar curvature R=2K. Other Riemann components follow 2D symmetries but are not separately returned. The metric derivative and connection-term fields both express ∂x g_yy=2Γ^y_xy g_yy=2ff', with the latter calculated via exact symbolic cancellation in fixed-width ports, not a separate runtime tensor solver. Independent SymPy reference derives all Christoffel and Riemann components from g and verifies every metric-compatibility component, Ricci and scalar contraction.

Examples: f=1 gives a flat Cartesian strip; f=x on x>0 gives flat polar-coordinate geometry despite nonzero Christoffel symbols; f=1+x² gives negative curvature; f=16−x² on |x|<4 gives positive curvature. y is an ordinary real coordinate, not implicitly identified as angular longitude; this backend does not define periodicity, global topology, embedding, sphere charts or arbitrary geodesic integration.

## Parallel transport in the warped metric

`warpedParallelTransport(f,path,s)` uses the positively oriented orthonormal frame e₁=∂x, e₂=f⁻¹∂y. For tangent components cosθ e₁+sinθ e₂, parallel transport has dθ=−f' dy. The returned edgeAngles are exact line integrals along the piecewise straight parameter path; angle is their sum. The frame is well-defined throughout the validated x interval. This integrates parallel transport along a prescribed curve, not a geodesic solver. Closed-path signedArea is the signed coordinate area (shoelace); curvatureFlux=∫K dA=−f'' times that area, with dA=f dxdy. For a simple counterclockwise unit square and f=1+x², angle=curvatureFlux=−2 radians. Reversal changes sign, and retracing cancels. Open paths have null area/flux. All values are unwrapped; physical orientation is modulo 2π and can later be visualized by applying cos and sin.

## Affine U(1) gauge connection and holonomy

`gaugeHolonomy(a,g,path,s)` accepts the one-form A=(a0+ax x+ay y)dx+(b0+bx x+by y)dy as [a0,ax,ay,b0,bx,by]. Gauge function χ=g0+gx x+gy y+gxx x²+gxy xy+gyy y² as six coefficients. Convention chooses Wilson phase exp(i∫A), A'=A+dχ. Transformed coefficients are exactly A plus [gx,2gxx,gxy,gy,gxy,2gyy]; may exceed the input bound (no repeated transformed-coefficient API). EdgePhases and gaugedEdgePhases are exact midpoint/trapezoid line integrals (affine coefficients along a straight segment). The original and transformed total phases differ by the gauge endpoint difference χ(end)−χ(start); closed loop phase is invariant. Curvature F=(bx−ay)dx∧dy is unchanged. For a closed path, signed coordinate area and curvatureFlux=F_xy times signed area are returned. For open paths, the loop-only fields are null. This is a globally defined abelian connection over a plane, not arbitrary gauge atlases, non-Abelian holonomy, quantized Chern numbers, sections or nontrivial bundles. Example A=x dy on the counterclockwise unit square has phase +1 regardless of quadratic gauge, reversed phase -1.

## Exact bounds and interfaces

JS exports from the geometry package; Python/Rust/Julia use snake_case names and Wolfram PascalCase. Named outputs have a common serialization order as the fixture fields; Rust provides typed structs with rows() for fixtures. Geometry fields: warp, warpPrime, warpSecond, metric, inverseMetric, christoffel, riemannXYXY, ricci, gaussian, scalar, metricYYDerivative, metricYYConnectionTerm. Transport fields: closed, edgeAngles, angle, signedArea, curvatureFlux. Gauge fields: closed, connectionAfter, edgePhases, gaugedEdgePhases, phase, gaugedPhase, gaugeEndpointDifference, curvature, gaugedCurvature, signedArea, curvatureFlux.

Integer capacity: W≤16·s²(1+16+256)≤1,118,208, |D|≤8,448, |E|≤32; W²<2⁴¹, |2WD|<2³⁵. Coordinate numerator ≤256, edge deltas ≤512, transformed coefficients ≤48. Every raw phase magnitude is <2²⁷ and 32-edge sum <2³²; raw gauge numerator |χ s²|<2²³; area numerator ≤32·2·256²<2²³; flux numerator with |F|≤32 fits <2²⁸. All sums, products and reductions are exact in JS safe integers and signed i64 Rust/Julia. Python/Wolfram use arbitrary precision. No GPU/SIMD: these tiny exact reference kernels are not measured high-throughput simulation workloads, and later acceleration requires actual parity/benchmarks and fallback.

## Evidence and formal scope

Independent `symbolic/curvature_holonomy.py` derives metric/curvature via exact SymPy connection and Riemann tensors, checks metric compatibility, and compares exact symbolic line integrals, gauge endpoint terms and oriented area integral on 150 deterministic shared cases (50 per API) including clockwise/self-intersecting/retraced, fractional coordinates, near-positive warp boundaries and maximum-path cases. Runtime suites replay all fixtures and guard malformed/oversize inputs and interior singularity. Wolfram source uses a success-true-only ReportSucceeded runner; runtime unavailable, no execution claim.

Lean models the actual rational scaled warp/prime and positive-domain guard (convex completed square, monotonic segments, concave endpoints), exact metric compatibility and curvature algebra from explicit connection coefficients, rational scaled edge and gauge formulas, path sum with recursive endpoint, gauge covariance per edge and telescoping/closed-loop invariance, signed loop flux by decomposition into antisymmetric and exact differential terms, and transport sign/curvature flux relation. Exact algebra, not a proof about FP integration, continuum-general differential topology or arbitrary curved geodesic solvers. Further work includes nonlinear metrics and general charts, geodesic integrators with convergence/error, non-Abelian holonomy, bundle topology and Chern classes.

Reproduction commands from repository root (toolchains on PATH):

```sh
python3 -B symbolic/curvature_holonomy.py
npm test
python3 -B -m unittest discover -s tests -p 'test_*.py'
rustc --edition=2021 --test rust/curvature_holonomy.rs -o /tmp/mathkit-holonomy-tests
/tmp/mathkit-holonomy-tests
julia --startup-file=no tests/curvature_holonomy.jl
lean lean/CurvatureHolonomy.lean
# Wolfram source runner, only if a licensed runtime is available:
wolframscript -file tests/curvature_holonomy.wl
```

Full local suites were run for JS, Python, standalone Rust test binaries and Julia test files. Hosted CI is a separate exact-head gate. Lean source requires Lean 4.36-compatible Std; all 28 named theorems were compiled and checked with `#print axioms` (standard Lean axioms only, no sorryAx). No Wolfram runtime was available.
