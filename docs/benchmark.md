# Comparing time integrators

Use a fixed interval, the same initial condition and a reference endpoint
independent of the solver. The following example uses $q'' = -q$, $q(0) = 1$,
$p(0) = q'(0) = 0$. Its exact solution is $(\cos t, -\sin t)$. The squared
radius $q^2 + p^2$ is constant. All quantities here are dimensionless.

```js
import {
  benchmarkSolver, convergenceOrder, rk4Step, implicitMidpointStep,
  stabilityResponse, symplecticDefect, jacobian
} from './js/numerical-analysis/index.js';

const rhs = (t, [q, p]) => [p, -q];
const end = [Math.cos(1), -Math.sin(1)];
const run = (method, n) => benchmarkSolver(method, rhs, 0, [1, 0], 1, n, end,
  ([q, p]) => [q*q + p*p], true);
const coarse = run(rk4Step, 10), fine = run(rk4Step, 20);
const order = convergenceOrder(coarse.error, fine.error); // approximately 4
const midpoint = run(implicitMidpointStep, 10);
const amp = stabilityResponse(implicitMidpointStep, 0, 2); // approximately i
const oneStep = z => implicitMidpointStep(rhs, 0, z, 0.1);
const defect = symplecticDefect(jacobian(oneStep, [1, 0]));
```

## What the report measures

`benchmarkSolver(step, f, t, y, target, steps, exact, observe, reverse)`
calls `step(f, time, state, h)` on a uniform grid, $h = (\text{target} - t)/\text{steps}$.
Give a non-empty real vector, a finite nonzero interval, a positive integer
step count and a reference vector of the same dimension as the state.
The optional `observe(y)` returns a fixed-length vector, one entry per
monitored quantity. For example, use energy, linear momentum components
or signed constraint residuals. Drift is relative to the initial reading.

| JavaScript field | Meaning |
| --- | --- |
| `state` | Final numerical state |
| `error` | Euclidean distance to the supplied endpoint |
| `relativeError` | Error divided by the norm of that endpoint, absent for a zero reference |
| `peakDrift` | Maximum absolute change in each observable over all grid points |
| `evaluations` | Calls to $f$ during the forward solve, including internal Newton trials |
| `seconds` | Elapsed time of the instrumented forward loop including observations |
| `reverseError` | Distance from the starting state after a backward sweep, absent unless requested |

An empty observable list in the result means no monitor was supplied.
Timing depends on the machine, callback and compilation. Warm up the method
and compare several runs. Reversal is off by default because reversing a
dissipative system can be ill-conditioned. A failed step propagates to the
caller. Use one-step methods here. BDF2 requires history and an adaptive
solver selects its own grid, so compare those separately against the
same reference at the target.

For leading error $C h^p$, refining by a factor $r$ gives a ratio of $r^p$.
`convergenceOrder(coarse, fine, ratio)` returns the difference of log errors
divided by $\log r$. Use positive errors and $r > 1$, normally 2. On the example
above the JavaScript test requires the observed RK4 order to lie within
0.001 of four. Implicit midpoint loses less than $10^{-11}$ in squared radius
in this test despite a larger endpoint error. Check more than one
refinement before inferring order. Roundoff, nonlinear solve tolerances
and stiffness can obscure it.

## Linear stability and symplecticity

`stabilityResponse(step, re, im)` applies one unit step to
$(x', y') = (\alpha x - \beta y, \beta x + \alpha y)$ from $(1, 0)$, where $\alpha$ is `re` and $\beta$ is `im`. This is the real
representation of $y' = \lambda y$ with $z = h\lambda = \alpha + i\beta$. It returns `real`,
`imag` and `gain`, which is $\lvert R(z)\rvert$. A gain above one means amplification.
Inspect the distance from one before classifying points near the stability
boundary. A pole of an implicit stability function can prevent convergence.

For $z = -100$, RK4's degree-four Taylor polynomial gives 4,004,901, whereas
backward Euler gives $1/101$. At $z = 2i$ the implicit midpoint response
$(2+z)/(2-z)$ equals $i$. The JavaScript test uses absolute tolerances of
$10^{-8}$ for the large RK4 value and $10^{-11}$ for the implicit probes.

`symplecticDefect(M)` computes the Frobenius norm of $M^T J M - J$ for an even
square matrix $M$. Group all $q$ before all $p$ and use $J$ with $I$ in the top-right
and $-I$ in the bottom-left block. Supply the step Jacobian at a point.
A small measured value is a local diagnostic. Numerical differentiation
and nonlinear solver tolerances can both contribute to the result.

## Other backends and independent checks

- [Python](../python/benchmark.py), [Julia](../julia/benchmark.jl) (module
  `SolverBenchmark`) and [Rust](../rust/benchmark.rs) use `benchmark_solver`,
  `convergence_order`, `stability_response` and `symplectic_defect`. Field
  names use snake case. Julia takes `observe` and `reverse` as keywords.
  In Rust pass all arguments explicitly and borrow the derivative as in
  `stability_response(|f,t,y,h| ode::rk4_step(f,t,y,h), -1.0, 0.0)`.
- [Wolfram Language](../wolfram/Benchmark.wl) provides `BenchmarkSolver`,
  `ConvergenceOrder`, `StabilityResponse` and `SymplecticDefect`. Use
  `None` for no monitor, then `True` to request reversal.
- [SymPy](../symbolic/benchmark.py) also derives the rational stability
  function $1 + z b^T (I - zA)^{-1} \mathbf{1}$ from a supplied Runge–Kutta tableau.
- [Lean](../lean/Benchmark.lean) checks refinement ratios, the complex
  gain identity, midpoint on the imaginary axis, canonical defect
  identities and the Euler oscillator round trip in exact arithmetic.

```sh
node --test tests/numerical-analysis/benchmark.test.mjs
python3 -m unittest discover -s tests -p 'test_benchmark.py'
rustc --test rust/benchmark.rs -o /tmp/mathkit-bench && /tmp/mathkit-bench
julia --startup-file=no tests/benchmark.jl
wolframscript -file tests/benchmark.wl
python3 symbolic/benchmark.py
lean lean/Benchmark.lean
```
