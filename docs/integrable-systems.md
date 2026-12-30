# Exact small integrable-system certificates

Bounded mathematical backend slice of #93. No arbitrary action-angle
coordinates, numerical time integration, soliton collision solver, NLS
simulation, perturbation study, UI or Pages deployment. Distinct from
the generic Hamiltonian/symplectic numerical integrator: these are
exact model-specific instantaneous and analytic reference certificates.

[JavaScript](../js/dynamical-systems/integrable.js),
[Python](../python/integrable.py), [Rust](../rust/integrable.rs),
[Julia](../julia/integrable.jl), [Wolfram](../wolfram/Integrable.wl),
[Lean](../lean/Integrable.lean).

## Open finite Toda lattice

For the dimensionless open chain H=Σ pᵢ²/2+Σ exp(qᵢ−qᵢ₊₁),
the Flaschka coordinates are aᵢ=(1/2) exp((qᵢ−qᵢ₊₁)/2),
bᵢ=−pᵢ/2. The open boundaries are a₀=aₙ=0. With L tridiagonal
symmetric, Lᵢᵢ=bᵢ and Lᵢ,ᵢ₊₁=Lᵢ₊₁,ᵢ=aᵢ, and B skew with
Bᵢ,ᵢ₊₁=aᵢ, Bᵢ₊₁,ᵢ=−aᵢ, the Lax convention is

```
L̇ = [B,L] = BL−LB.
ȧᵢ = aᵢ(bᵢ₊₁−bᵢ),  ḃᵢ=2(aᵢ²−aᵢ₋₁²).
```

`todaLax(a,b,scale)` takes integer numerator arrays of length
n−1 and n with 2≤n≤4, each |coordinate|≤100, and integer
1≤scale≤100. The physical coordinates are numerator/scale.
The returned arrays include signed or zero a as an algebraic extension;
only a>0 corresponds to the above exponential mechanical coordinate
chart, and zero denotes a decoupled boundary/link. Negative a is not
an assertion of negative exponential coupling. Invalid shapes, types
and bounds fail explicitly.

All matrices and derivatives are exact integer arrays in row-major
order: `L` and `B` have denominator scale, `Ldot` is the exact
commutator with denominator `derivativeScale=scale²`. `aDot` and
`bDot` are its first upper off-diagonal and diagonal, also denominator
scale². No approximation of a future trajectory. `moments` contains
[power,Tr L^power numerator,scale^power,directional derivative
numerator,scale^(power+1)] for powers 1…n. The implementation actually
multiplies matrices and evaluates the derivatives using
m Tr(L^(m−1)L̇); it does not hard-code zero. In exact real Toda flow these
derivatives vanish by cyclic trace and commutation of L with its powers.
For example, Tr L²=Σ bᵢ²+2Σ aᵢ²=H/2 under the positive mechanical chart.

`determinant=[valueNumerator,scale^n,directionalDerivativeNumerator,
scale^(n+1)]` computes the leading-principal tridiagonal recurrence
Dᵢ=bᵢDᵢ₋₁−aᵢ₋₁²Dᵢ₋₂ (D₀=1,D₁=b₁) and its product-rule
directional derivative in the same loop, not by inverting L. Hence
singular L is valid. Both determinant and spectral trace directions
vanish, not a proof of time stepping or numerical energy conservation
for an arbitrary integrator.

Integer safety: matrix entries ≤100; crude commutator element bound
8×10⁴, P=L³ entries ≤4²×100³, the largest trace-derivative product
bound 4×4×4×(4²×100³)×8×10⁴ <10¹⁴. Tridiagonal leading minor
and derivative terms are bounded using the 4! Leibniz products
and product rule; all intermediates below 2⁵³, within signed i64.
Denominator scale^(n+1)≤10¹⁰. Julia checks scalar bounds before
converting even narrow signed/unsigned integer types. JavaScript
canonicalises signed zero in matrix and determinant outputs.

## Exact KdV one-soliton profile

For u_t+6u u_x+u_xxx=0, use u=2κ² sech² θ,
θ=κ(x−4κ²t−x₀), κ>0. Set z=tanh θ. The rational exact reference
`kdvSoliton(p,q,s)` encodes κ=p/s, z=q/s, integers 1≤p,s≤20,
−s≤q≤s. It is a profile sample in the tanh-coordinate domain, **not**
a rational evaluation of tanh at arbitrary x,t. |z|=1 denotes limiting
tails at spatial infinity, not finite x. Reconstruct θ=atanh(z) only
for |z|<1 if a floating display is needed.

The returned rational pairs [numerator,positiveDenominator] (not
necessarily reduced) give u, ux, uxx, uxxx, ut, nonlinear=6u ux,
residual=ut+nonlinear+uxxx, speed=4κ², and full-line integral invariants:

```
u = 2κ²(1−z²)
ux = −4κ³ z(1−z²)
uxx = −4κ⁴(1−z²)(1−3z²)
uxxx = 16κ⁵ z(1−z²)(2−3z²)
ut = −4κ² ux
mass = ∫u dx = 4κ
l2 = ∫u² dx = 16κ³/3
hamiltonian = ∫(ux²/2−u³) dx = −32κ⁵/5.
```

Derivatives follow from d/dx=κ(1−z²)d/dz. The residual uses a common
denominator s¹⁰, with numerator formed by adding three actual
terms, not hard-coded. All products are exact bounded integers
(tanh-coordinate magnitude ≤20 and p≤20, s¹⁰≤20¹⁰≈10¹³,
even the conservative largest residual intermediate <10¹⁵).
The integral invariants are analytic for this solitary travelling
wave on the full line, not numerical integrals over a finite simulation
domain or a general proof for KdV solutions.

## Independent evidence and limitations

The independent [SymPy oracle](../symbolic/integrable.py) derives
Toda Flaschka differential equations separately, checks symbolic Lax
compatibility and exact directional derivatives of the trace powers
and determinant for n=2,3,4, and verifies the KdV PDE residual/analytic
integrals by differentiating and substituting z. 195 Toda cases and
74 KdV cases (including zero/signed links, singular L, max coordinates,
both tails and centre), 125 cross-language exact fixtures.

Lean gives exact matrix multiplication and trace cyclicity,
Lax matrix symmetry/skew/compatibility, positive powers commuting
with L and zero trace directions (2- and 3-site positive trace moments
embed in a zero-padded 4-site matrix). It proves exact tridiagonal
determinant recurrence derivative zero for 2,3,4 sites and KdV numerator
residual and polynomial antiderivative endpoint algebra. The calculus
transformation and full-line integrals are independently checked in
SymPy, not claimed as Lean continuum-PDE or integration theorems.
No broad integrability, long-time convergence, arbitrary lattice
or soliton-collision claim. Tiny bounded branch-dependent exact
reference algebra has no meaningful GPU/SIMD acceleration here.
Wolfram source test runner uses ReportSucceeded; actual runtime absent.

### Executed checks

* `npm test`: 72 passed (2 new).
* `python -m unittest discover -s tests -p 'test_*.py'`: 35 passed (2 new).
* `rustc --test rust/<module>.rs` for all standalone modules, default
  and explicit 2021 editions: 30 tests passed per edition.
* Julia 1.11.7 all `tests/*.jl`: 499 assertions (144 new).
* Lean 4.36.0 all modules compile; 29 new axiom reports, only
  propext/Classical.choice/Quot.sound or none, no sorryAx.
* `python symbolic/integrable.py`: independent exact SymPy
  checks passed. Wolfram source structure checked, runtime unavailable.
