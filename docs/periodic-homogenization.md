# Exact periodic layered homogenization

Partial #53 bounded one-dimensional scalar model. Distinct #123 steady advection layer, #122/#158 constant coefficient FEM, #157 constant coefficient collocation, #161 periodic nonlinear spectral evolution. No unmerged dependency, no general homogenization theorem or production UI.

## Domain and exact solution

`periodicLayeredHomogenization(widths,conductivities,periods,left,right,forcing)` solves −(a_N u′)′=f, constant forcing f, Dirichlet u(0)=left, u(1)=right, on [0,1]. The coefficient a_N is periodic with N complete periods; each contains two or three phases in the supplied order, positive integer widths 1–16 normalized to their sum, positive integer conductivities 1–64; N=1…64, integer Dirichlet/force values ±1000. This is linear scalar elliptic mathematics, not a physical transient/safety model. Input shape and scalars are validated before arithmetic; JS sparse arrays are refused, Julia narrow/unsigned integers normalized safely, Rust standalone input checked before conversion.

Flux convention **q=a_N u′** (negative physical Fick flux), so q′=−f and q(x)=q₀−fx. Let w_N=1/a_N, R(x)=∫₀ˣw_N, M(x)=∫₀ˣt w_N(t)dt, R̄=R(1)>0. Then
`q₀=(right−left+f M(1))/R̄`,
`u(x)=left+q₀R(x)−fM(x)`.
The solution is continuous, with continuous flux across interfaces and piecewise quadratic value; derivative may jump. Returned samples are the interface **and half-layer midpoint** values, not a full continuous mesh solver. Each segment has zero-based sample indices, phase and period, conductivity, one-sided endpoint gradients and exact flux balance q(right)−q(left)=−fΔx. The endpoint certificate directly checks left/right recovered. This yields the weak solution for this precise positive piecewise-constant model by integration by parts on each layer, cancelling the interface fluxes.

Harmonic effective coefficient a_eff=1/R̄ (weighted reciprocal mean). Effective solution u_eff(x)=left+Δx+f R̄ x(1−x)/2, q_eff,0=Δ/R̄+f/2. Returned totalResistance, firstResistanceMoment, initialFlux, effectiveInitialFlux and their difference are exact reduced rational pairs.

## Conditional continuum bound, not just sampled error

Let D=max(w_N)−min(w_N), period length 1/N, e(x)=R(x)−R̄ x. Complete periods have zero primitive increment; within the unfinished period |w_N−R̄|≤D and length≤1/N, thus |e(x)|≤D/N=:b. Integration by parts gives m(x)=M(x)−R̄ x²/2=x e(x)−∫₀ˣe(t)dt, |m(x)|≤2b, and |m(1)|≤b because e(1)=0. The exact flux difference (q₀−q_eff,0)R̄=f m(1), so |q₀−q_eff,0|≤|f|b/R̄. Algebraically
`u−u_eff=q₀ e−f m+(q₀−q_eff,0)R̄ x`,
hence **uniform error bound** `|u−u_eff|≤(|q₀|+3|f|)D/N` for every x∈[0,1]. The returned bound is exact for this model, conservative rather than sharp, not generic multiscale convergence. q₀ remains bounded as N varies for fixed phase data and forcing, giving O(1/N). The sample check uses the same exact scaled arithmetic and also checks e and m at returned endpoints/midpoints. maxSampleError is deliberately **not** a continuum maximum; independent oracle also checks all exact interior stationary extrema of the piecewise quadratic error against the bound. Equal coefficients give D=0 and exact identity; no source forcing still has finite microscopic slope jumps but flux unchanged.

## Exact arithmetic and proof scope

Doubled tick grid L=2 N sum(widths)≤6144, conductivity scale A=∏a_i≤262144. R(s/L)=r/(A L), M(s/L)=m/(2 A L²), incremental r←r+(A/a_i)Δs, m←m+(A/a_i)(s_out²−s_in²). This allows exact common-denominator arithmetic for u and its error; denominator crossing is done algebraically using shared scales rather than multiplying unrelated rationals. For bounded inputs Rnum≤A L, Mnum≤A L², |Qp|≤5000 A L², denominator 2 L Rnum; intermediate absolute values in the returned scaled expressions <10^34, safely under 2^127. JS/Python/Wolfram return numerator/denominator strings, native Rust/Julia pairs. All exact, no floating tolerances.

Lean formalizes actual layer resistance/moment step and half subdivision, integrated resistance/width bridge, repeated resistance and harmonic coefficient, exact boundary/flux/continuous interface and solution increments, primitive bound for bounded reciprocal contrasts, exact error identity and conditional moment/uniform bound, finite sample count. The continuum integration-by-parts/zero-period primitive facts are explicit mathematical hypotheses linked by the derivation above; Lean is not a generic PDE/functional-analysis theorem or FP solver proof.

72 independent Fraction/SymPy exact piecewise solutions with stationary quadratic extremum checks; selected exact sample/segment records replayed across ports, independent stress checks all samples. Run `node --test tests/analysis/periodic-homogenization.test.mjs`, `python -m unittest discover -s tests -p test_periodic_homogenization.py`, `rustc --test rust/periodic_homogenization.rs` (default/2021), `julia tests/periodic_homogenization.jl`, `python symbolic/periodic_homogenization.py`, `lean lean/PeriodicHomogenization.lean`. Wolfram runner `wolframscript -file tests/periodic_homogenization.wl` source-only if unavailable; ReportSucceeded failure exit. Small exact O(N phases) recurrence, no executed GPU/SIMD or performance claim. No production Pages; registry union at integration.
