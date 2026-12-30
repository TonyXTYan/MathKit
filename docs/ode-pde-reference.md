# Analytic ODE and discrete PDE reference

Partial backend for #35/#36. Existing fixed, adaptive, stiff, symplectic and diagnostics routines remain unchanged; active periodic diffusion #11/#14 and causal linear-response #109 remain independent.

## ODE references

- logisticReference(x,r,t) evaluates x′=r x(1−x), 0≤x≤1, |r|≤16, 0≤t≤32. Equilibria and zero time/rate are exact. Log-odds update uses a branch-stable logistic transformation; values close enough to boundaries round to 0 or 1. Rate is per time unit; normalized carrying capacity is 1.
- dampedOscillatorReference(x,v,omega,gamma,t) returns [position, velocity] for x″+2γx′+ω²x=0: |x|,|v|≤10⁵⁰, 2⁻²⁰≤ω≤16, 0≤γ≤16, 0≤t≤32. Handles under-, critical, and overdamping; discriminant uses |ω−γ|(ω+γ); small q t uses fourth-degree cosine/sinc or cosh/sinhc terms and cancellation-aware C−γS. For overdamped q t≥0.05, assemble slow/fast root amplitudes, including rationalized slow root −ω²/(γ+q), instead of subtracting nearly equal exponentials. Exactly coalesced roots use the small-q branch. Decay may underflow legitimately; near-zero output relative error is conditioned by cancellation in initial modal amplitudes. No blanket relative accuracy, transcendentals proof or arbitrary-scale guarantee.
- Existing rk4Step is reused in fixed-h refinement tests against logistic and damped oscillator references; no duplicate integrator. Existing Lean ODE/Adaptive/Benchmark proofs remain reusable.

## PDE schemes

All state arrays have finite elements of absolute magnitude ≤10¹⁰⁰ on input. Return new arrays; reject inconsistent shapes, nonfinite/unbounded input and out-of-domain CFL. One wave update may exceed the next input magnitude bound; that is not a claim of unconditional stability. Repeated calls require admissible numeric scale.

- upwindTransport(values,c): periodic grid length 3–4096, signed Courant c=a Δt/Δx ∈[-1,1]. For c≥0 donor is left; negative c uses right. Convex weight (1−|c|)u+|c|donor. Exact ±1 shifts, c=0 identity, equal donor/current short circuit. Exact arithmetic preserves total and local min/max; floating sums are approximate. First-order upwind, not high-order/no-diffusion transport.
- waveStart(values,vdt,c,boundary), waveStep(previous,current,c,boundary): grid length 3–4096, c=waveSpeed Δt/Δx ∈[0,1]; fixed (both ends zero including vdt/previous) or periodic. vdt is Δt times velocity, not raw velocity. Start u¹=u⁰+vdt+c²Δ₂u⁰/2; leapfrog u^{n+1}=2uⁿ−u^{n−1}+c²Δ₂uⁿ. Equivalent weighted form uses stable complement (1−c)(1+c). Refuses positive c if c²<2⁻¹⁰²¹ (under-resolved half-weight). Exact Fourier modes have coefficient A=1−2c² sin²(θ/2), invariant E=u²+old²−2A u old. Coercive only when |A|<1; c=1 and zero/Nyquist repeated-root modes do not guarantee universally bounded displacement. Periodic mean evolves linearly, including physical nonzero mean velocity. Fixed boundaries homogeneous; no arbitrary Neumann/absorbing boundary.
- laplaceJacobi(values,rows,cols): equal physical spacing, 3–128 rows/columns, row-major, fixed boundary copied unchanged. One Jacobi iteration computes interior neighbor mean and max magnitude of update residual (discrete Laplacian times h²/4). Exact maximum principle and nonexpansion; no claim of convergence rate or physical steady-state tolerance. Caller chooses stopping criterion.
- Stencils use compensated sums to reduce cancellation; sum before division for Laplace; tiny-weight operations rescale when all input magnitudes are tiny to preserve subnormal constants. No general float error guarantee for mixed extreme scales, near-cancelled contributions, or subnormal output. Exact examples include 10¹⁰⁰ wave cancellation, cancellation-critical Laplace mean 0.5 and smallest binary64 constant states. Linear work and storage per grid update.

## Verification and limits

symbolic/ode_pde_reference.py uses independent 100-digit mpmath matrix exponential (exact critical/fast-root special cases) and logistic formula; SymPy verifies logistic derivative and characteristic identity; exact Fraction stencil references verify 326 fixtures including adjacent damping floats, highly overdamped tiny ω, critical/fast modes, CFL extremes, signed shifts, fixed rectangular boundaries, subnormal/cancellation cases. On meshes 32/64/128/256, transport max errors 0.0743235/0.0378343/0.0190939/0.00959223 (≈first order), wave 0.00189361/0.000473189/0.000118284/0.0000295702 (≈second order). Harmonic x²−y² is exact Jacobi fixed point. Measured convergence cases, not general theorem proofs.

lean/OdePdeReference.lean faithfully models exact logistic growth-factor update, damped oscillator modal/fundamental algebra, donor-cell/periodic transport, wave start/leapfrog, modal recurrence and Jacobi stencil. Forty-eight named theorems include logistic composition/domain, modal root decomposition, finite periodic exact mass for both directions, exact quadratic wave consistency, mean evolution, CFL modal coefficient interval, invariant/strict-margin modal energy bound, Jacobi max/min/nonexpansion, harmonic fixed point and weighted-wave equivalence. Not proof of machine floating point, transcendental evaluation, general ODE/PDE convergence or full fixed-boundary wave energy. Existing exact integrator proof modules cover actual RK4/midpoint coefficients; reused numerical API tested against references.

Run from repo root:

    npm test
    python3 -m unittest discover -s tests -p 'test_*.py'
    python3 symbolic/ode_pde_reference.py
    for f in rust/*.rs; do rustc --test "$f" -o /tmp/mathkit-rust-test && /tmp/mathkit-rust-test || exit; done
    for f in tests/*.jl; do julia --startup-file=no "$f" || exit; done
    for f in lean/*.lean; do lean "$f" || exit; done
    (cat lean/OdePdeReference.lean; grep '^theorem ' lean/OdePdeReference.lean | sed -E 's/^theorem ([^ ]+).*/#print axioms MathKit.OdePdeReference.\1/') | lean --stdin
    wolframscript -file tests/ode_pde_reference.wl

Actual Node 24.24.0, Python 3.12.16, Rust 1.101.0, Julia 1.11.7, Lean 4.36.0, SymPy 1.14, mpmath 1.3.0. Node 73 tests, Python 36, Rust 34 executions (31 unique; 3 original solver tests rerun by nested reused integrator), Julia 2,408 assertions, all nine Lean files compiled, 48 theorem axiom audits without sorryAx. 326 independent exact/high-precision fixtures. Wolfram implementation/test supplied but NOT executed (runtime absent; subnormal behavior particularly needs real validation).

CPU performance smoke: 4096 cells (Laplace 64×64), 100 steps, Node 24.24, warmup once/five runs median elapsed: upwind 81.83ms, periodic wave 107.11ms, Laplace 20.28ms. No accelerator available; no GPU/SIMD benchmark or claim. Packed GPU/SIMD implementation appropriate for larger meshes but requires genuine parity, stability and measured throughput/fallback.

Remaining #35/#36: phase portraits/direction-field UI, general equilibrium/stability and stiff nonlinear examples, live solver comparisons/invariant overlays; nonhomogeneous boundaries, variable coefficients, higher-order transport, 2D waves, multilevel/iterative steady-state convergence and performance. No UI, issue closure or GitHub Pages activation.
