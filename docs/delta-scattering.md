# Exact point-interaction scattering and resolvent

Bounded mathematical reference for #91. No lab UI, production Pages,
arbitrary-potential solver, general resonances, numerical spectral
densities, integral-equation discretisation, or physical device modelling.
The QMKit finite-potential scattering solver is a separate simulation:
this is an exact singular boundary-condition reference.

[JavaScript](../js/analysis/delta-scattering.js),
[Python](../python/delta_scattering.py), [Rust](../rust/delta_scattering.rs),
[Julia](../julia/delta_scattering.jl), [Wolfram](../wolfram/DeltaScattering.wl),
[Lean](../lean/DeltaScattering.lean).

## Defined model and exact representation

Dimensionless H=−d²/dx²+γδ(x), equivalently ℏ²/(2m)=1, real γ,
energy E=κ², real incident and outgoing wave number κ>0 on both sides.
Boundary conditions are continuity of ψ at x=0 and derivative jump
ψ′(0⁺)−ψ′(0⁻)=γψ(0). No mass or wave-number mismatch, loss, energy
dependence, or finite barrier. For a left-incident unit plane wave,
ψ=e^{iκx}+r e^{−iκx} to the left and t e^{iκx} to the right:

```
r = γ/(2iκ−γ),  t = 2iκ/(2iκ−γ)
t = 1+r,       2iκ r = γt.
R = |r|² = γ²/(4κ²+γ²), T = |t|² = 4κ²/(4κ²+γ²), R+T=1.
```

`deltaScattering(k,g,scale)` takes three exact integers: 1≤k≤10⁴,
−10⁴≤g≤10⁴, 1≤scale≤10⁴. They mean κ=k/scale and γ=g/scale.
Set h=2k and d=h²+g²>0; values returned as unreduced exact
`[realNumerator,imaginaryNumerator,positiveDenominator]` triples,
or `[numerator,denominator]` real rationals in pole data. All numeric
components are safe integers: h≤20000, d≤5×10⁸, the largest
denominator h*d≤10¹³ and all displayed numerator products ≤2×10¹².
The runtime performs no floating-point division, rounding, special
function or complex-number approximation. Consumers may convert to
floating-point for display; exact equality checks should use
arbitrary-precision integers when multiplying large returned values.
The API rejects k=0, invalid type/magnitude and nonpositive scale.
Negative coupling is allowed. Julia validates/normalises signed and
unsigned integer inputs before arithmetic; JavaScript normalises signed zero.

Reflection and transmission are [−g²,−hg,d] and [h²,−hg,d].
`flux=[g²,h²,d]` gives [R numerator,T numerator,common denominator],
not amplitudes. Incoming order [A,D] = wave incident from left/right;
outgoing [B,C] = left/right moving away, so `scattering` is
[[r,t],[t,r]]. This convention gives S†S=I for real γ and equal wave
numbers. The transfer matrix `transfer` maps [A,B]→[C,D] where A,C
are positive-direction plane wave amplitudes and B,D negative direction:

```
M = [[1 + γ/(2iκ), γ/(2iκ)],
     [−γ/(2iκ), 1 − γ/(2iκ)]]
det M=1, M† diag(1,−1) M=diag(1,−1).
```

The exact integer matrix uses common denominator h. These are physically
distinct conventions: M is flux-indefinite pseudo-unitary, not generally
unitary in the ordinary Euclidean norm.

## Outgoing resolvent and rank-one correction

Use the convention G=(E+i0−H)⁻¹, so (d²+κ²)G₀=δ,
G₀(x,y)=e^{iκ|x−y|}/(2iκ). In particular the derivative jump at x=y is +1.
The point interaction has rank-one correction

```
G(x,y) = G₀(x,y) + γ G₀(x,0) G₀(0,y)/(1−γ G₀(0,0))
       = a₀ exp(iκ|x−y|) + c exp(iκ(|x|+|y|)),
a₀ = 1/(2iκ), c = γ/[(2iκ)(2iκ−γ)].
G(0,0)=1/(2iκ−γ)=a₀+c.
```

The exact triples `greenFree`, `greenOrigin`, `greenCorrection`
give a₀, G(0,0), c respectively. Phase factors depend on x,y and are
not numerically evaluated by this backend. For y≠0 the correction
supplies precisely the derivative jump 2iκc e^{iκ|y|}=γG(0,y);
for y=0 the source and interaction jumps coexist,
(2iκ−γ)G(0,0)=1. An opposite resolvent convention (H−z)⁻¹
would give the negative kernel; do not mix these.
For E=κ²>0, the local continuum spectral density at the interaction
point has πρ(E)=−Im G(0,0)=h*scale/d; this follows from the returned
exact origin coefficient and is not a general spatial spectral-density
solver. The attractive bound-state delta contribution is separate.

## Analytic pole, attractive bound state and threshold

`deltaPole(g,scale)` is separate from the positive-k scattering API.
If g=0 the scattering pole cancels (returns null / None / nothing).
For g≠0 the analytic denominator has its simple root κ_p=−iγ/2;
`poleImag=[−g,2scale]` is its imaginary coordinate. For γ<0 the pole
is on the positive imaginary axis, χ=−γ/2>0. There is one square-integrable
bound state ψ_b(x)=√χ exp(−χ|x|), E_b=−χ², with derivative jump
−2χψ_b(0)=γψ_b(0). The returned `boundEnergy=[−g²,4scale²]`
and `boundNormSquared=[−g,2scale]` encode E_b and the square of
the normalisation **amplitude** χ (not the state norm, which is one).
For repulsive γ>0 the pole is on the negative imaginary axis: no
normalisable bound state, so bound energy and amplitude fields are null.
G(0,0) has complex-κ residue 1/(2i)=−i/2 at the attractive root;
this is not an energy-variable residue or a generic resonance result.

At κ→0 with fixed nonzero γ, r→−1 and t→0, while G(0,0) tends to
−1/γ. With γ=0, r=0,t=1 and the free Green factor diverges at κ→0.
Hence the joint zero-strength/zero-energy limit depends on path.
We reject the exact threshold rather than divide by zero or report a
scattering state with vanishing incoming flux.

## Verification and limitations

[Independent SymPy reference](../symbolic/delta_scattering.py) solves
the wave and derivative matching equations using symbolic linear solves,
builds transfer coefficients by differentiating the solved outgoing
amplitudes, verifies S†S=I, M†JM=J and determinant one, solves the scalar
resolvent correction, checks jump identities, simple pole residue,
free cancellation and bound-state L² normalisation. 244 exact cases
(including ±maximum coupling and k/scale extremes), 138 deterministic
shared fixtures, no floating tolerances.

Lean matches the actual pair-of-integers numerators and
positive denominator, continuity/jump equations, S unitarity
(diagonal and cross terms), transfer determinant and flux pairings,
origin/correction Green identities, pole sign/root and bound energy.
No general self-adjoint extension theorem, continuum spectral theorem,
analytic continuation domain theorem or FP correspondence beyond the
documented integer bounds. Exact pole normalisation integral is checked
symbolically, not claimed as a Lean theorem. Scalar branch-dependent
algebra has no meaningful GPU/SIMD route here; no acceleration claims.
Wolfram fixture source uses ReportSucceeded; actual runtime unavailable.

### Executed checks

* `npm test`: 72 passed (2 new).
* `python -m unittest discover -s tests -p 'test_*.py'`: 35 passed (2 new).
* `rustc --test rust/<module>.rs` for all standalone modules, default
  and explicit 2021 editions: 30 tests passed per edition.
* Julia 1.11.7 all `tests/*.jl`: 647 assertions (292 new).
* Lean 4.36.0 all modules compile; 24 new axiom reports, only
  propext/Classical.choice/Quot.sound or none; no sorryAx.
* `python symbolic/delta_scattering.py` independent exact SymPy
  symbolic and numerical-rational checks passed.
* Wolfram: source only, runtime unavailable.
