# Bounded 1D Poisson finite elements and energy variation

Partial common backend slice for #49 and #51. No time stepping, generic LDL,
unmerged imports, full variational calculus, PDE convergence theorem or UI.

## Contract and units

Solve the dimensionless model −u''=f(x), f(x)=a+b x+c x² on a finite
interval with a piecewise-linear hat basis. Mesh is 2–17 **strictly
increasing integer** nodes in [-8,8] (at most 16 elements). The three
ascending integer force coefficients are in [-8,8]; prescribed values/flux
are in [-16,16]. The left endpoint has a prescribed Dirichlet value.
Right boundary is either Dirichlet (kind "dirichlet", default) or prescribed
outward derivative u'(right)=q (kind "flux"); the fixed left boundary
avoids the pure-Neumann null space. An optional integer trial nodal vector
in [-16,16] must satisfy the fixed values, never a prescribed slope.
All outputs below are canonical rational strings, exactly "0", "12",
"-3/5", etc. No arbitrary-precision input, arbitrary real mesh coordinates
or floating approximation is accepted. Rust/Julia use bounded i128,
JS BigInt, Python and Wolfram exact integers. Julia validates each scalar
before converting it to Int128, including unsigned/narrow/BigInt cases.

JS: `poissonFem1D(mesh, force, left, right, kind='dirichlet', trial=null)`
from `@tonyxtyan/mathkit/numerical-analysis`; Python/Julia/Rust equivalents
`poisson_fem_1d` (Rust takes Boundary enum and optional trial slice);
Wolfram `PoissonFem1D`. Inputs are never mutated.

- elementStiffness[e] is 1/h_e, the factor of [[1,-1],[-1,1]], with
  elementLoads[e]=[leftHatLoad,rightHatLoad].
- stiffnessDiagonal, stiffnessOffDiagonal specify the assembled symmetric
  tridiagonal stiffness before eliminating constraints. loads is the
  assembled volume load (not the natural boundary flux).
- values and slopes are the exact nodal solution and constant element
  derivatives. weakResidual = K u − F − q e_right (q=0 for Dirichlet):
  entries at free nodes are exactly zero; entries at fixed nodes are the
  reactions, which need not be zero.
- energy J(u)=Σ h_e s_e²/2 − Σ F_i u_i − q u_right.
  trial (or null) returns energy, weakResidual, gap=J(trial)−J(solution),
  and variationEnergy=Σ h_e(s_trial−s_solution)²/2. For an admissible trial
  these last two are exactly equal and nonnegative.

## Actual assembly and direct algorithm

On element [x_i,x_{i+1}] of width h>0 let t=(x−x_i)/h.
Expand f=A+B t+C t², where A=a+b x_i+c x_i², B=h(b+2c x_i), C=c h².
The left/right hats are 1−t,t; their exact integrated load numerators
at scale 12 are h(6A+2B+C) and h(6A+4B+3C). Assemble into integer
array F12. Local stiffness is the standard derivative bilinear form
on the two linear hats. This is exact polynomial integration, not
numerical quadrature.

Let P_i=Σ_{j=1}^i F12_j be the prefix of interior loads, P_0=0,
L=Σ h_i. Use a common positive denominator D.
For two fixed values l,r, D=12L and

    S0 = 12(r-l) + Σ_i h_i P_i
    S_i = S0 - L P_i.

For right natural derivative q, D=12, S0=F12_last+12q+P_last and
S_i=S0−P_i (P_last is the final element's interior prefix).
Then u_0 numerator U0=D l, U_{i+1}=U_i+h_i S_i, slopes are S_i/D,
values U_i/D. Each free-node weak residual is the adjacent slope
difference minus F12_i/12, with the above natural endpoint term.
This exploits the 1D path structure; there is no matrix inversion,
generic LDL, dense linear solve or dependency on another draft.

Scaled energy numerator over 2D² is
    Σ h_i S_i² − (D/6) Σ F12_i U_i − 2D q U_right.
For integer trials, H=Π h_i and D_T=DH permit exact trial slopes
S_T=(D_T t_{i+1}−D_T t_i)/h_i. Verify the integer gap
E_T−H² E = Σ h_i(S_T−H S_i)² before returning the certificate.

All loops are bounded linear passes (O(n) arithmetic operations and
storage, apart from integer bit-cost and rational formatting). Width
sum ≤16 and each positive h≤2^h imply H≤2^16. |A|≤584, |B|≤2176,
|C|≤2048; each element scaled load magnitude <2^19,
sum absolute loads/prefixes <2^24. D<2^8, |S|<2^30, |U|<2^35.
D_T<2^24, trial U_T<2^28 and |S_T|<2^29; |H S|<2^46.
A loose original energy numerator bound <2^70 and trial/gap/variation
numerator envelope <2^105 follow by substituting these bounds into the
finite sums. All lie well inside signed i128 (and denominators are
positive), so widened arithmetic and canonical reduction are safe on
this validated domain. Lean checks final arithmetic envelopes, not
formal derivation of all input-to-machine bounds.

## Lean and independent evidence

Lean `FemPoisson.lean` implements exact rational scaled load and slope-prefix
formulas, cumulative nodal recursion, proves exact reference hat moments
and stiffness action, interior stationarity and both endpoint conditions,
normalized slope/node correspondence, finite summation by parts, scaled
energy identity, actual Dirichlet/flux solver minimizer under positive
width/compatible variations, gap, nonnegativity and zero-variation
uniqueness with the fixed left endpoint. The integration moments are
specified using exact rational monomial moments, not a formal real
integral implementation; continuous weak/Sobolev theory, approximation
error, mesh-size convergence, general elliptic/elasticity, arbitrary
quadrature, integral constraints and machine equivalence are unproved.
The actual finite rational formula is connected, not a floating PDE claim.

`symbolic/fem_poisson.py` uses SymPy exact physical-coordinate polynomial
integration to assemble hats independently, constructs full stiffness,
solves the free submatrix directly and calculates energy/weak residual
and variation norm from the resulting matrix. Its 65 fixtures cover
nonuniform/reversed-sign source, both boundary types, extreme bounds,
one-element/fixed affine and natural cases, and deterministic varied
meshes and admissible trial values. Fixtures compare exact canonical
rational strings across executable ports; no error tolerance.
Run from root:

- `npm test`
- `python3 -m unittest discover -s tests -p 'test_*.py'`
- `python3 symbolic/fem_poisson.py` (SymPy optional independent check; --write intentionally regenerates fixture)
- `rustc --test rust/fem_poisson.rs -o /tmp/fem-poisson && /tmp/fem-poisson`
- `julia --startup-file=no tests/fem_poisson.jl`
- `lean lean/FemPoisson.lean`
- `wolframscript -file tests/fem_poisson.wl` (source-only, runtime unavailable; runner uses ReportSucceeded)

Executed in this isolated draft: Node 24.24.0 72/72, Python 3.12.16 35/35, Rust 1.101.0 30/30, Julia 1.11.7 433 assertions (78 new FEM), SymPy 1.14.0 65 exact cases. Lean 4.36.0 all nine modules compile; 38 named FEM theorems axiom-audited (standard axioms only/no sorryAx) and four concrete examples compile. Wolfram source/test checked for delimiters only; no executable was found, so no Wolfram runtime claim.

GPU/SIMD is not a suitable measured acceleration for this ≤16-element
exact integer/rational scalar path; no performance claims. Larger
floating sparse-mesh algorithms and accelerator parity are separate.

## Possible visual designs (not implemented)

1. Mesh-and-assembly inspector: draggable legal integer mesh/trial nodes,
   hat selection, per-element load/stiffness highlights and animated
   accumulated global tridiagonal entries with reaction/free-node markers.
2. Energy/weak-residual workbench: exact minimizer overlaid with trial curve,
   residual arrows at each free node and energy-gap/variation-energy
   readouts; toggle fixed value/natural derivative and emphasize identical
   gap certificates, not decorative curves. On small screens stack the
   mesh and a synchronized matrix/energy tab. Accessible keyboard inputs,
   explicit signs, labels, numerical readouts, reset and undo are needed
   before review. No Pages or production UI changes.
