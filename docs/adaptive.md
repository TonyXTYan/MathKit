# Explicit steps and adaptive integration

For $y' = f(t, y)$, give the derivative as a non-empty real vector with
the same length as the state. For example, solve $x'' + x = t$ with $x(0) = 1$,
$x'(0) = 0$ from $t = 0$ to $t = 1$.

```js
import { integrateAdaptive } from './js/numerical-analysis/index.js';

const result = integrateAdaptive((t, [x, v]) => [v, t - x], 0, [1, 0], 1, {
  method: 'dopri5', atol: 1e-12, rtol: 1e-10
});
result.time;  // 1
result.state; // approximately [0.6988313211, -0.3817732907]
```

The solver returns `time`, `state`, `accepted` and `rejected`. The last two
count successful and discarded trial steps. Use an earlier target to integrate
backwards. The final trial ends at the target. If start and target coincide,
both counts are zero and the derivative is never evaluated.

## Choosing a method

| Method | Advancing order | Lower order | Derivative calls per trial |
| --- | --- | --- | --- |
| `dopri5` (default), Dormand–Prince | 5 | 4 | 7 |
| `rkf45`, Fehlberg | 5 | 4 | 6 |
| `bs`, fixed-depth Bulirsch–Stoer | 6 | 4 | 13 |

Both embedded Runge–Kutta pairs advance with the fifth-order weights.
Their local error estimate is $h$ times the weighted sum of the slopes with
weights $b_5 - b_4$. The implementation evaluates all stages afresh at each trial.

The Bulirsch–Stoer variant varies the step size and keeps the extrapolation
depth fixed. For $n = 2, 4, 6$ take $d = h/n$, $z_0 = y$ and $z_1 = y + d f(t,y)$.
Use modified midpoint and smooth the end,

```math
z_{j+1} = z_{j-1} + 2d f(t + jd, z_j) , \qquad
M_n = \frac{z_{n-1} + z_n + d f(t + h, z_n)}{2} .
```

Extrapolate in $1/n^2$ for the error $e$ and the next state $y_{\text{next}}$,

```math
\begin{aligned}
U &= M_4 + \frac{M_4 - M_2}{3} , & V &= M_6 + \frac{4(M_6 - M_4)}{5} ,
\\ e &= \frac{V - U}{8} , & y_{\text{next}} &= V + e .
\end{aligned}
```

All three methods accept a trial if every component satisfies

```math
\lvert e_i\rvert \le \text{atol} + \text{rtol} \, \max(\lvert y_i\rvert, \lvert y_{\text{next},i}\rvert) .
```

Let $E$ be the largest ratio of the left to the right side. The next step
magnitude is multiplied by $0.9 E^{-1/5}$, bounded between 0.2 and 5.
Zero estimated error gives a factor of 5. The exponent reflects the leading
degree-five local error of the lower-order method. Rejection leaves the
state and time untouched. These are local estimates. To assess the error
at the target, repeat the calculation with tighter tolerances. All methods
are explicit and can require very small steps for stiff systems.

## Options and entry points

The default absolute tolerance `atol` is $10^{-9}$ and must be positive. The
relative tolerance `rtol` defaults to $10^{-6}$ and may be zero. The default first
trial spans the interval. Supply a smaller positive `initialStep` for a long
interval or a field with a limited domain. `maxSteps` is a positive integer
counting all attempts, including rejections, and defaults to 10,000.

| Language | Call |
| --- | --- |
| [JavaScript](../js/numerical-analysis/adaptive.js) | `integrateAdaptive(f, t, y, target, options)` |
| [Python](../python/adaptive.py) | `integrate_adaptive(f, t, y, target, method="dopri5")` in `python.adaptive` |
| [Julia](../julia/adaptive.jl) | `Adaptive.integrate_adaptive(f, t, y, target; method="dopri5")` |
| [Rust](../rust/adaptive.rs) | `integrate_adaptive(f, t, &y, target, Options::default())` |
| [Wolfram Language](../wolfram/Adaptive.wl) | `IntegrateAdaptive[f,t,y,target,"dopri5",Automatic,10^-9,10^-6,10000]` |

Use `initial_step` and `max_steps` in Python and Julia keyword arguments and
Rust's `Options`. Rust uses `Some(h)` for a supplied initial step and
`Method::Dopri5`, `Method::Rkf45` or `Method::Bs`. Wolfram Language uses
positional options in the order shown, with the initial step second.

Non-finite data or trial states, inconsistent vector lengths, unresolved
steps and exhausted attempt budgets raise exceptions in JavaScript, Python
and Julia. Rust returns `Err` and Wolfram Language returns `$Failed`.
Choose units so that stages, elapsed times and error scales are representable.

## Fixed steps

The additional one-step functions take `(f, t, y, h)`, accept signed $h$ and
return a new state like [midpoint and RK4](ode.md). Set $k_1 = f(t,y)$.
For a two-stage method set $k_2 = f(t + ch, y + ch k_1)$.

| JavaScript | Python, Julia, Rust, SymPy | Wolfram Language | Increment |
| --- | --- | --- | --- |
| `eulerStep` | `euler_step` | `EulerStep` | $h k_1$ |
| `heunStep` | `heun_step` | `HeunStep` | $h(k_1 + k_2)/2$ with $c = 1$ |
| `ralstonStep` | `ralston_step` | `RalstonStep` | $h(k_1 + 3k_2)/4$ with $c = 2/3$ |

On $y' = t^2$ from zero with $h = 1$, Euler adds 0, Heun adds $1/2$ and Ralston
adds the exact $1/3$. Euler is first order. Heun and Ralston are second order.

## Checks

Run each suite independently from the repository root.

```sh
node --test tests/numerical-analysis/adaptive.test.mjs
python3 -m unittest discover -s tests -p 'test_adaptive.py'
rustc --test rust/adaptive.rs -o /tmp/mathkit-adaptive && /tmp/mathkit-adaptive
julia --startup-file=no tests/adaptive.jl
wolframscript -file tests/adaptive.wl
python3 symbolic/adaptive.py
lean lean/Adaptive.lean
```

The driven oscillator above has $x(t) = t + \cos t - \sin t$ and
$v(t) = 1 - \sin t - \cos t$. The double-precision tests require a Euclidean
error below $10^{-10}$ at $t = 1$ and after integrating back to zero. The Wolfram
test uses `atol = rtol = 10^-5` and checks each component at $t = 1$ within
$10^{-5}$, then tests backwards integration with quadratic forcing.

[SymPy](../symbolic/adaptive.py) supplies `embedded_step(f, t, y, h, method)`
for one exact trial, returning the higher-order state and the difference
from the lower order. It checks stage times, polynomial forcing and the
Taylor coefficients of the amplification factors on $y' = \lambda y$.

[Lean](../lean/Adaptive.lean) checks both Runge–Kutta pairs using exact
rational coefficients. The advancing weights meet all order conditions
through five. The embedded weights meet those through four and fail a
fifth-order condition. Lean also checks the fixed methods' linear
amplification, Heun and Ralston on quadratic forcing, cancellation of
the $1/n^2$ and $1/n^4$ extrapolation terms, and the component acceptance
inequality. The proofs concern exact arithmetic and give no global
floating-point error bound.
