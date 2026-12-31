# Solving implicit steps

For a fast decaying mode $y' = -1000y$ with $y(0) = 1$, a step of 0.1 s
multiplies the exact solution by $\exp(-100)$. Backward Euler gives $1/101$.
Implicit midpoint gives $-49/51$, leaving an oscillation almost as large
as the starting value. Stability alone is a poor test of accuracy here.

```js
import { solveLinear } from './js/linear-algebra/index.js';
import { backwardEulerStep, newtonSolve } from './js/numerical-analysis/index.js';

solveLinear([[0, 2], [1, 2]], [4, 7]); // [3, 2]
newtonSolve(([x]) => [x*x - 2], [0.01]).root; // approximately [√2]
backwardEulerStep((t, [y]) => [-1000*y], 0, [1], 0.1); // approximately [0.009901]
```

## Small dense systems and derivatives

- [`solveLinear(A,b)`](../js/linear-algebra/dense.js) solves $A x = b$. It divides
  each equation by the largest absolute coefficient in its row and pivots
  on the largest remaining entry in each column. It rejects a zero row or
  a scaled pivot of magnitude at most $n$ times machine epsilon for $n$ equations.
  This is a numerical rank check. An ill-conditioned system can still pass.
- [`gradient(f,x)`, `hessian(f,x)` and `jacobian(F,x)`](../js/numerical-analysis/implicit.js)
  accept functions of a vector. Lowercase $f$ returns a scalar. Capital $F$
  returns a vector of any fixed positive length. Jacobian rows are outputs
  and columns are inputs. The Hessian is symmetric.
- `newtonSolve(F,x,{tolerance,maxIterations})` requires one equation per
  unknown. Each iteration solves $J d = F(x)$ with the numerical Jacobian,
  then tries $x - \alpha d$. Start at $\alpha = 1$ and halve down to $2^{-24}$ until the
  infinity norm of the residual strictly decreases. The result contains
  `root`, `residual` (that norm) and `iterations`. The positive absolute
  tolerance defaults to $10^{-12}$ and the positive integer limit to 32.

Centred first differences use spacing $\varepsilon^{1/3} \max(1, \lvert x_i\rvert)$, with $\varepsilon = 2^{-52}$.
For second differences use $\varepsilon^{1/4}$ instead. These choices balance quadratic
truncation error against rounding proportional to $\varepsilon/h$ or $\varepsilon/h^2$ respectively.
Diagonal Hessian entries use three samples, mixed entries the four corners
of a coordinate rectangle. Keep variables and function values well scaled.
The neighbourhoods and trial points must lie in the function's domain.

## Fixed implicit methods

Each step takes `(f,t,y,h)` for $y' = f(t,y)$, returning a new vector at $t + h$.
Signed steps are allowed. A zero step copies the state. BDF2 takes a fifth
argument `previous`, the state at $t - h$. Keep $h$ constant and start the
history with a one-step method of at least second order, such as midpoint.

| JavaScript | Python, Julia and Rust | Order | Factor for $y' = \lambda y$, $z = h\lambda$ |
| --- | --- | ---: | --- |
| `backwardEulerStep` | `backward_euler_step` | 1 | $1/(1 - z)$ |
| `implicitMidpointStep` | `implicit_midpoint_step` | 2 | $(2 + z)/(2 - z)$ |
| `trapezoidalStep` | `trapezoidal_step` | 2 | $(2 + z)/(2 - z)$ |
| `gaussLegendre4Step` | `gauss_legendre4_step` | 4 | $(12 + 6z + z^2)/(12 - 6z + z^2)$ |
| `radauIIA3Step` | `radau_iia3_step` | 3 | $(6 + 2z)/(6 - 4z + z^2)$ |
| `bdf2Step` | `bdf2_step` | 2 | $(3 - 2z)y_{n+1} = 4y_n - y_{n-1}$ |

Backward Euler evaluates $f$ at the endpoint. Implicit midpoint evaluates
it at the average time and state. Trapezoidal averages the two endpoint
derivatives. BDF2 solves $3y_{n+1} - 4y_n + y_{n-1} = 2h f(t + h, y_{n+1})$.

For the two-stage methods write $k_i = f(t + c_i h, Y_i)$. Solve the coupled
equations $Y_i = y + h \sum_j A_{ij} k_j$. The abscissae $c_i$ are row sums of $A$.

- Gauss–Legendre uses rows $(1/4, 1/4 - d)$ and $(1/4 + d, 1/4)$ with
  $d = \sqrt{3}/6$. The output is $y + h(k_1 + k_2)/2$.
- Radau IIA uses rows $(5/12, -1/12)$ and $(3/4, 1/4)$. Return the last stage.

The numerical steps start every unknown stage at $y$. They reuse the damped
Newton solve with 32 iterations and a residual tolerance of $10^{-12}$ times
the larger infinity norm of the initial and current stage vectors. A small
residual does not guarantee a small integration error. If convergence fails,
reduce the step or rescale the variables. Repeat with half the step to check
accuracy and rebuild the BDF2 history after a step change.

## Other entry points

Use non-empty finite vectors and square matrices for linear solves.
JavaScript and Python take arrays of rows for matrices, Julia a matrix
and Rust a slice of row vectors. Invalid data, failed linear solves,
unresolved times and failed Newton iterations raise exceptions in JavaScript,
Python and Julia, return `Err` in Rust and `$Failed` in Wolfram Language.

- [Python](../python/implicit.py) and [Julia](../julia/implicit.jl) expose
  `solve_linear`, `gradient`, `jacobian`, `hessian` and `newton_solve` in
  `python.implicit` and `Implicit`. Use `tolerance` and `max_iterations`
  as keyword arguments.
- [Rust](../rust/implicit.rs) uses the same names. Pass
  `NewtonOptions::default()` as the third argument to `newton_solve`.
- [Wolfram Language](../wolfram/Implicit.wl) exports `SolveLinear`,
  `NumericalGradient`, `NumericalJacobian`, `NumericalHessian` and
  `NewtonSolve[f,x,tolerance,limit]`. Capitalise the JavaScript step names
  and use `BDF2Step` for the multistep method.
- [SymPy](../symbolic/implicit.py) calculates exact derivatives and the
  undamped `newton_map` on a symbolic column. For a field affine in $y$,
  `implicit_step(method,f,t,y,h,previous)` solves the stage equations
  exactly. Use `"be"`, `"midpoint"`, `"trapezoidal"`, `"gl4"`, `"radau3"` or
  `"bdf2"`. Supply `previous` only for BDF2. For nonlinear fields
  `stage_equations` returns the unknowns, residuals and output expression.

## Checks

Run each suite independently from the repository root.

```sh
npm test
python3 -m unittest discover -s tests -p 'test_implicit.py'
rustc --test rust/implicit.rs -o /tmp/mathkit-implicit && /tmp/mathkit-implicit
julia --startup-file=no tests/implicit.jl
wolframscript -file tests/implicit.wl
python3 symbolic/implicit.py
lean lean/Implicit.lean
```

The suites check the scalar formulas above at $z = -100$ to $10^{-10}$ absolute
error, using $y_n = 1$ and $y_{n-1} = 2$ for BDF2. The JavaScript and Python tests
also compare exponential decay over $[0,1]$ in 8 and 16 steps. The error ratio
must be within 4% of 2 raised to the method order. For polynomial examples
the derivative tolerances are $10^{-8}$ for first and $10^{-6}$ for second derivatives.

[Lean](../lean/Implicit.lean) checks individual row operations, affine
Newton correction, polynomial difference identities, scalar stability
relations and BDF2 on quadratic data and zero forcing. These are exact
algebraic checks. They leave conditioning, rounding and nonlinear
convergence outside the proof.
