# Fixed steps for systems of ordinary differential equations

For a state `y` at time `t`, supply a function `f(t, y)` giving the components of
`dy/dt` in the same order. Each method returns a new state at `t + h`. Use a
negative step to integrate backwards. A zero step copies the state without
evaluating the derivative.
For more explicit methods and automatic step selection, see
[adaptive integration](adaptive.md). For separable Hamiltonians, see
[symplectic steps](symplectic.md).

## A driven oscillator

Take x″ + x = t, x(0) = 1 and x′(0) = 0. With y = (x, v) and v = x′, the
derivative is (v, t − x). From the repository root, try one step in Node.

```js
import { midpointStep, rk4Step } from './js/numerical-analysis/index.js';

const f = (t, [x, v]) => [v, t - x];
midpointStep(f, 0, [1, 0], 0.1); // [0.995, -0.095]
rk4Step(f, 0, [1, 0], 0.1);      // [0.9951708333333333, -0.0948375]
```

Both methods start with k₁ = f(t, y) and k₂ = f(t + h/2, y + hk₁/2).
Explicit midpoint returns y + hk₂. Classical RK4 also computes
k₃ = f(t + h/2, y + hk₂/2) and k₄ = f(t + h, y + hk₃), then returns
y + h(k₁ + 2k₂ + 2k₃ + k₄)/6.

For this initial state the midpoint result is (1 − h²/2, −h + h²/2).
Substituting the other stages adds (h³/6 + h⁴/24, h³/6 − h⁴/24) for RK4.
The one-step tests allow an absolute error of 10⁻¹⁵ in each coordinate.

## Calling the methods

All four implementations take `(f, t, y, h)` and use double precision.

| Language | Entry points | State and derivative |
| --- | --- | --- |
| [JavaScript](../js/numerical-analysis/ode.js) | `midpointStep`, `rk4Step` from `@tonyxtyan/mathkit/numerical-analysis` | Array or Float64Array, returns an array |
| [Python](../python/ode.py) | `from python.ode import midpoint_step, rk4_step` | List or tuple of floats or integers, returns a list |
| [Rust](../rust/ode.rs) | `ode::midpoint_step`, `ode::rk4_step` | Pass `&[f64]` and a function `FnMut(f64, &[f64]) -> Vec<f64>`. Returns `Result<Vec<f64>, &'static str>` |
| [Julia](../julia/ode.jl) | `include("julia/ode.jl")` then `using .ODE` for `midpoint_step`, `rk4_step` | Real vectors, returns a `Vector{Float64}` |

Use a non-empty vector and return the same number of derivatives. All
components, intermediate states and times must be finite. A nonzero step must
give a midpoint distinct from both ends in floating-point arithmetic. Invalid
data raise exceptions in JavaScript, Python and Julia. Rust returns `Err`.

The [Wolfram Language version](../wolfram/Ode.wl) also accepts exact rational inputs.

## Checking accuracy

The exact oscillator solution is x(t) = t + cos t − sin t and
v(t) = 1 − sin t − cos t. At t = 1 the tests compare the numerical state
with this solution using Euclidean distance.

| Method | Maximum test error with 20 steps | Expected error with 10 steps divided by error with 20 |
| --- | --- | --- |
| Explicit midpoint | 6 × 10⁻⁴ | 4 |
| Classical RK4 | 8 × 10⁻⁸ | 16 |

The tests allow 1% relative error in each ratio. They also integrate y′ = y²
from y(0) = 1 backwards in 20 steps. Since y(t) = 1/(1 − t), y(−1) = 1/2.
The absolute tolerances are 3 × 10⁻⁴ for midpoint and 2 × 10⁻⁸ for RK4.

For smooth solutions over a fixed interval, the global errors scale as h² and h⁴
respectively in the convergence regime. Choose the step by repeating the
calculation with half the step size. Both methods can become unstable for
stiff equations. Very small steps can amplify the effect of rounding.

Run each suite independently from the repository root with the corresponding
language installed.

```sh
npm test
python3 -m unittest discover -s tests -p 'test_ode.py'
rustc --test rust/ode.rs -o /tmp/mathkit-ode-tests && /tmp/mathkit-ode-tests
julia --startup-file=no tests/ode.jl
```

## Exact arithmetic and algorithm checks

The following checks run independently from the repository root. Lean uses the
standard library alone. The symbolic checks use SymPy.

```sh
python3 symbolic/ode.py
lean lean/Ode.lean
wolframscript -file tests/ode.wl
```

- In [SymPy](../symbolic/ode.py), `step(RK4, f, t, y, h)` applies the tableau
  to a symbolic column vector. Substitute `MIDPOINT` for the other method.
  `order_residuals` checks the rooted-tree equations through order four.
- In Wolfram Language, load `Get["wolfram/Ode.wl"]` and call
  `MidpointStep[f,t,y,h]` or `RK4Step[f,t,y,h]`. Return a list from `f[t,y]`.
  Invalid states or slopes give `$Failed`. With h = 1/10 the driven oscillator
  gives (238841/240000, −7587/80000) after one RK4 step.
- [Lean](../lean/Ode.lean) checks the exact rational tableau coefficients.
  Midpoint meets both conditions through order two and fails a third-order
  condition. RK4 meets all eight conditions through order four. The proofs
  also check the stage times on affine and cubic forcing respectively.

For the scalar test equation y′ = λy let z = hλ. Lean derives the amplification
factors R₂ and R₄ by unfolding the stages. They are the exponential series
truncated after degree two and four respectively. A forward step followed by
a backward step multiplies y by 1 + z⁴/4 for midpoint and by
1 + z⁶(8 + z²)/576 for RK4. Neither method is generally reversible.

These are exact algebraic identities. The order checks do not prove a global
error bound for arbitrary right-hand sides or cover floating-point rounding.
