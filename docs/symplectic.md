# Symplectic steps for separable Hamiltonians

Use these methods for an autonomous Hamiltonian $H(q, p) = T(p) + V(q)$ in
canonical coordinates. Supply two vector functions. The drift rate $D(p) = \nabla T(p)$
is the velocity, and the kick rate $K(q) = -\nabla V(q)$ is the rate of change of
momentum. For example, a mass $m$ gives $D(p) = p/m$. Supply the force with its
sign included.

A drift of duration $a$ changes only $q$, adding $a D(p)$. A kick of duration $b$
changes only $p$, adding $b K(q)$. Each is an exact flow of one part of $H$.
For smooth $T$ and $V$ these flows and their compositions preserve the canonical
symplectic form in exact arithmetic. In several dimensions this relies on the
symmetry of the two rate Jacobians. Arbitrary callbacks need not have that
property.

## One step of a harmonic oscillator

For $H = (p^2 + q^2)/2$, take $q = 1$, $p = 0$ and $h = 0.2$ in dimensionless units.

```js
import { velocityVerletStep } from './js/numerical-analysis/index.js';

const drift = p => p;
const kick = q => q.map(x => -x);
const next = velocityVerletStep(drift, kick, [1], [0], 0.2);
```

The first half kick gives $p = -0.1$. Drifting gives $q = 0.98$, then the final
half kick gives $p = -0.198$. Pass `next.q` and `next.p` to the next step.
Position Verlet instead puts the drift on both sides of a full kick and
gives $(0.98, -0.2)$. The two Euler orderings give $(0.96, -0.2)$ for kick first
and $(1, -0.2)$ for drift first.

## Methods

All functions take `(drift, kick, q, p, h)` and return a new state with fields
`q` and `p`. The table counts evaluations per nonzero step. For a string such
as KDK, read the stages from left to right.

| JavaScript | Python, Rust, Julia and SymPy | Order | $K$ calls | $D$ calls | Stages |
| --- | --- | ---: | ---: | ---: | --- |
| `symplecticEulerKickStep` | `symplectic_euler_kick_step` | 1 | 1 | 1 | KD |
| `symplecticEulerDriftStep` | `symplectic_euler_drift_step` | 1 | 1 | 1 | DK |
| `velocityVerletStep` | `velocity_verlet_step` | 2 | 2 | 1 | KDK leapfrog |
| `positionVerletStep` | `position_verlet_step` | 2 | 1 | 2 | DKD leapfrog |
| `ruth3Step` | `ruth3_step` | 3 | 3 | 3 | KDKDKD |
| `yoshida4Step` | `yoshida4_step` | 4 | 4 | 3 | 3 velocity Verlet steps |
| `yoshida6Step` | `yoshida6_step` | 6 | 10 | 9 | 9 velocity Verlet steps |

Euler uses a full step of each flow. In either Verlet order, the first and
last stages each take $h/2$. Ruth's third-order method uses fractions
$(7/24, 2/3, 3/4, -2/3, -1/24, 1)$ of $h$ in the displayed order.

For [Yoshida's symmetric composition](https://doi.org/10.1016/0375-9601(90)90092-3)
apply the previous symmetric method with steps $ah$, $bh$, $ah$. Choose

```math
a = \frac{1}{2 - 2^{1/r}} , \qquad b = 1 - 2a .
```

With $r = 3$ this raises velocity Verlet
to order four. With $r = 5$ the same construction raises order four to six.
The weights satisfy $2a + b = 1$ and $2a^r + b^r = 0$, cancelling the leading
odd error. Adjacent kicks share one position, so their durations add.

Verlet and Yoshida steps reverse under $h \to -h$ in exact arithmetic. Undo
one Euler ordering with the other ordering at $-h$. Ruth's method is asymmetric.
Ruth and Yoshida take some negative substeps. Make sure every stage remains
in the domain of both parts of the Hamiltonian, especially near a singularity.
Use a fixed step and check accuracy by halving it. Symplecticity alone gives
no guarantee of energy conservation, phase accuracy or stability at a given $h$.

## Interfaces

Use non-empty, equal-length real vectors for $q$, $p$ and the two returned rates.
Use consistent units so that $h$ times each rate has the units of its updated
vector. A zero step copies the state without evaluating the rates. Use pure
functions of one vector. The numerical methods require finite inputs and
intermediate values, including representable nonzero stage lengths for a
nonzero step.

- [JavaScript](../js/numerical-analysis/symplectic.js) accepts arrays or
  `Float64Array` vectors and returns ordinary arrays.
- [Python](../python/symplectic.py) uses `from python.symplectic import velocity_verlet_step`
  or the desired function. Pass lists or tuples. The named tuple contains lists.
- [Rust](../rust/symplectic.rs) takes callbacks of type
  `FnMut(&[f64]) -> Vec<f64>` and state slices. Each function returns
  `Result<State, &'static str>`.
- [Julia](../julia/symplectic.jl) uses `include("julia/symplectic.jl")` and
  `using .Symplectic`. Use vectors and read the resulting named tuple.
- [Wolfram Language](../wolfram/Symplectic.wl) uses `Get["wolfram/Symplectic.wl"]`.
  Capitalise the first letter of the JavaScript name, as in
  `VelocityVerletStep[Identity, Function[q, -q], {1}, {0}, 1/5]`.
  The result is an association with keys `"q"` and `"p"`. Invalid data
  give `$Failed`. For fast numerical Yoshida steps use a machine-real $h$.
  Keeping the roots exact can produce large expressions.
- [SymPy](../symbolic/symplectic.py) uses the Python names from
  `symbolic.symplectic`. Callbacks receive column matrices. For exact
  arithmetic use integers, rationals and real expressions. Rust returns
  `Err` on invalid data. JavaScript, Python and Julia raise exceptions.

## Checks and tolerances

For $H = \exp(p) + \exp(q)$ and $q(0) = p(0) = 0$ the solution is
$q(t) = t - \log(\cosh t)$, $p(t) = -t - \log(\cosh t)$. Differentiating gives
$q' = 1 - \tanh t = \exp(p)$ and $p' = -1 - \tanh t = -\exp(q)$, so this also
tests a nonlinear drift. JavaScript, Python, Rust and Julia compare the
Euclidean error at $t = 1$ for 10 and 20 steps. The error ratio must be
within 3% of 2 raised to the method's order.

| Order | Maximum error in the 20-step test |
| ---: | ---: |
| 1 | 0.04 |
| 2 | 0.0005 |
| 3 | 0.000006 |
| 4 | 0.0000005 |
| 6 | 0.0000000003 |

The numerical suites also check negative steps. Wolfram Language checks
the oscillator at $t = 0.2$. Its one-step error limits for Ruth, Yoshida 4
and Yoshida 6 are $5 \times 10^{-5}$, $10^{-5}$ and $5 \times 10^{-7}$ respectively.

The SymPy script expands products of exponentials in two noncommuting
letters. Each word of length $m$ in $\exp(h(D + K))$ has coefficient $1/m!$
after removing $h^m$. It checks all coefficients through the stated order
and finds a discrepancy one degree higher for each method. Both Yoshida
roots lie in the exact field generated by the positive fifteenth root of 2.

[Lean](../lean/Symplectic.lean) checks preservation of the canonical
two-form by any product of shear Jacobians for one coordinate–momentum
pair. It proves reversal identities for the two Euler orderings, both
Verlet orderings and symmetric triple compositions, plus kick fusion,
Ruth's weight conditions and the two triple-weight identities given the
corresponding odd root. These algebraic results do not bound rounding error.

Run the independent checks from the MathKit root.

```sh
node --test tests/numerical-analysis/symplectic.test.mjs
python3 -m unittest discover -s tests -p 'test_symplectic.py'
rustc --test rust/symplectic.rs -o /tmp/mathkit-symplectic-tests && /tmp/mathkit-symplectic-tests
julia --startup-file=no tests/symplectic.jl
wolframscript -file tests/symplectic.wl
python3 symbolic/symplectic.py
lean lean/Symplectic.lean
```
