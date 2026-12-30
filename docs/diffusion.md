# When diffusion grows

Heat spreads and evens out. Yet a computer that takes too long a time step turns a
smooth picture into a growing checkerboard.

In the [lab](../labs/diffusion/), paint something hot and something cold and let it spread. Then
choose **Too long**. A checkerboard comes up out of nothing and soon hides everything. Now
choose **Half**. The checkerboard goes, and the picture underneath has spread
just as it should have. It was never damaged, only hidden: each wave on the grid is multiplied by its own
gain at every step, whatever the other waves do.

The plot beside it shows those gains. Inside the band from −1 to 1 a wave
shrinks or holds. Below −1 it flips and grows, and the checkerboard is the first to
get there. The lab draws every second step, so a wave that flips doesn't flicker.
It stops at 10¹², before rounding eats into the picture.

## The puzzle

Even out a hot block in as few steps as you can. Steps at the limit take 32. Long steps are unstable, but they do
most for the broad waves, which are the slow ones. Follow them with short steps, which wipe out what the long
ones blew up. All gains multiply, so the order makes no difference, apart from rounding.
With steps of 0.6, 1, 3 and 9 limits the block can be evened out in 12, for example six, two, two and two of them.
A search through every combination finds none with 11.

This is the idea behind Chebyshev or super time stepping, which chooses the lengths so that the product of the gains
stays as small as possible over the whole range of rates.

## Spatial frequencies

Consider the heat equation with constant diffusivity D > 0 and periodic
boundaries. On axis i let Nᵢ ≥ 2 be the cell count and hᵢ > 0 the spacing.
In the centred approximation, the second derivative is the sum of the values
one step either way, minus twice the centre, divided by hᵢ². For a discrete
Fourier mode, a step multiplies the value by exp(±2πi kᵢ/Nᵢ).
The two neighbours contribute 2 cos(2π kᵢ/Nᵢ) times the centre. Thus the
amplitude obeys a′ = −r a, where

    r(k) = 4 D Σᵢ sin²(π kᵢ/Nᵢ) / hᵢ² ,    0 ≤ kᵢ < Nᵢ.

The frequency nearest half a cycle per cell maximises each term. One maximum
therefore uses kᵢ = floor(Nᵢ/2) on every axis. On an odd axis the reflected
index gives the same value and the sine squared is strictly less than one.
The spatial operator is diagonal in the orthonormal Fourier basis. Forward
Euler multiplies each coefficient by 1 − Δt r, so for Δt ≥ 0 the discrete
Euclidean norm never increases for any initial field precisely when
Δt ≤ 2 / max r. The zero mode has gain one throughout.

This is a sharp stability test for the specified discretisation. It says
nothing about accuracy at the limit, positivity of individual cells or
stability for spatially varying diffusivity.

## A larger step with four stages

Put x = Δt r ≥ 0 for each mode. Applying the stages to a′ = −r a gives
these signed gains. The last column gives the gain of a fastest mode
when the grid takes the largest stable step for that method.

| Method | Gain R(x) | Largest stable step | Fastest gain |
| --- | --- | --- | --- |
| Forward Euler | 1 − x | 2 / max r | −1 |
| Heun (explicit trapezoidal) | 1 − x + x²/2 | 2 / max r | +1 |
| Classical RK4 | 1 − x + x²/2 − x³/6 + x⁴/24 | ρ / max r | +1 |

Heun's gain is ((1 − x)² + 1)/2. It stays positive and exceeds one
precisely when x > 2. For RK4 the following identities give the interval.

    24 R(x) = (x² − 2x)² + 8(x − 3/2)² + 6
    24 (R(x) − 1) = x p(x)
    p(x) = x³ − 4x² + 12x − 24

The first line makes the gain positive. Since 3 p′(x) = (3x − 4)² + 20,
the cubic increases strictly. Its only root is ρ ≈ 2.7852935634052816,
so R(x) ≤ 1 exactly up to that root for x ≥ 0. At the limiting step for
either Heun or RK4 a fastest wave persists with its original sign.
Even though the update is stable, that wave should have decayed.

## JavaScript

```js
import { periodicDiffusion, diffusionStepLimit, diffusionGain } from './js/numerical-analysis/index.js';

const grid = periodicDiffusion([8, 6], [1, 1], 1);
grid.fastest;                                  // [4, 3]
grid.maxRate;                                  // 8 per second
grid.maxStep;                                  // 0.25 seconds
diffusionGain(grid.rate([4, 3]), grid.maxStep); // -1
const dt = diffusionStepLimit(grid.maxRate, 'rk4'); // ≈ 0.34816 seconds
diffusionGain(grid.maxRate, dt, 'rk4');             // ≈ 1
diffusionGain(grid.maxRate, grid.maxStep, 'heun');  // 1
```

Use `'euler'` (default), `'heun'` or `'rk4'` as the last argument to both
functions. The step limit requires a strictly positive maximum rate.
The gain accepts zero rate or zero step, and returns one in either case.
The existing `grid.maxStep` is always the Euler limit.

To update the values themselves with Euler, take the steps.

```js
import { eulerDiffusion } from './js/numerical-analysis/index.js';

// Values, shape, spacing, diffusivity, step and number of steps.
eulerDiffusion([1, 0, 0, 0], [4], [1], 1, 0.25, 2); // Float64Array [0.375, 0.25, 0.125, 0.25]
```

The cells of a grid come in one list, with the last axis running fastest. `eulerDiffusion` takes unstable steps too,
since showing them is the point, and refuses a result that overflows.

Use arrays with one entry per axis. In SI units give metres and m²/s.
The [implementation](../js/numerical-analysis/diffusion.js) rejects invalid
indices, non-positive spacings and unresolved rate scales.
Near the limit, rounding a computed step can change the sign of a stability
comparison. Leave a safety margin in applications.

The [tests](../tests/numerical-analysis/diffusion.test.mjs) enumerate all
modes on grids of one to four dimensions. They apply the spatial stencil to
cosines at the origin and compare rates within 3 × 10⁻¹⁴ in the tested units.
They also check the exact sign reversal on an even grid. The values after several
Euler steps are compared with the gain of each wave in one to three dimensions, below and above the limit.
Both counts of the puzzle, 32 and 12, are in the tests too.

## Lean proof

The [periodic diffusion proof](https://github.com/TonyXTYan/physlib_MathematicalPhysics/blob/bd0f50a61a63b58cfa1fb721299f049064edbb13/PhyslibMathematicalPhysics/NumericalAnalysis/PeriodicDiffusion.lean)
derives the stencil on a cosine, locates a fastest mode on every axis
and proves the sharp modal bound in `stable_iff`. The theorem
`gain_at_limit` explains the persistent sign flip. These results use
exact real arithmetic. The JavaScript tests cover rounding separately.

The [Runge–Kutta proof](https://github.com/TonyXTYan/physlib_MathematicalPhysics/blob/bee289860f64ff47b8e1e6cf0a975aecf2cc7736/PhyslibMathematicalPhysics/NumericalAnalysis/RungeKuttaDiffusion.lean)
derives both polynomials from their stages and encloses ρ between
2.7852935634052816 and 2.7852935634052817. The theorems `heun_stable_iff`,
`rk4_stable_iff` and `gains_at_limits` use the maximum over the whole grid.

## Other backends

The following implementations compute the spectrum and the signed gain.
The field update `eulerDiffusion` is available in JavaScript. Use one entry
per axis and number modes from zero in every language. Cell counts must
be integers from 2 to 2⁵³ − 1.

[Python](../python/diffusion.py), [Rust](../rust/diffusion.rs) and
[Julia](../julia/diffusion.jl) use `periodic_diffusion` and `diffusion_gain`.
The fields are `fastest`, `max_rate` and `max_step`. Evaluate a decay rate
with `grid.rate(mode)`. In Rust pass slices, then check the returned `Result`.
Python raises `ValueError` and Julia raises `ArgumentError` for invalid inputs.

```python
from python.diffusion import periodic_diffusion, diffusion_gain, diffusion_step_limit

grid = periodic_diffusion([5, 4], [1, 0.5], 1)
assert grid.fastest == (2, 2)
assert grid.rate((2, 2)) == grid.rate((3, 2))
assert diffusion_gain(grid.max_rate, 1.01 * grid.max_step) < -1
dt = diffusion_step_limit(grid.max_rate, "rk4")
assert diffusion_gain(grid.max_rate, 1.01 * dt, "rk4") > 1
```

Julia uses the same method strings and argument order as Python. Rust
provides `Method::Euler`, `Method::Heun` and `Method::Rk4`. For example, use
`Method::Rk4.step_limit(grid.max_rate)?` and `Method::Rk4.gain(rate, dt)?`.
The two-argument Rust function `diffusion_gain` retains Euler behaviour.

In [Wolfram Language](../wolfram/Diffusion.wl), call
`g = PeriodicDiffusion[{8,6},{1,1},1]`, then
`DiffusionGain[g["rate"][{4,3}], g["maxStep"]]`. The other association
keys are `"fastest"` and `"maxRate"`. For RK4 use
`dt = DiffusionStepLimit[g["maxRate"], "rk4"]` and
`DiffusionGain[g["maxRate"], dt, "rk4"]`. The cubic root is exact for
exact inputs. Invalid inputs return `$Failed`.
The example checks run under Mathics, independently of a Wolfram installation.

## Checks

The [Python tests](../tests/test_diffusion.py) enumerate every mode of grids
in one to four dimensions. They apply the stencil to cosines at the origin
and compare rates within 3 × 10⁻¹⁴ in the tested units. Rust, [Julia](../tests/diffusion.jl)
and [Wolfram Language](../tests/diffusion.wl) include the mixed 5 by 4 case
and check the same sign reversal on the 8 by 6 grid. The [SymPy check](../symbolic/diffusion.py)
constructs the periodic stencil matrices for 2 through 6 cells and compares
their exact characteristic polynomials with the predicted spectra.
It also recovers the two Runge–Kutta gains from their stages and checks the
rounding of ρ to binary64 using the exact signs at adjacent rounding boundaries.

JavaScript and Python compare gains with independent calls to the existing
Heun and RK4 steppers on all modes of 2, 3, 5, 8 and 13 cells. They check
zero, half the limit, and 0.999, 1 and 1.001 times the limit, with absolute
tolerance 3 × 10⁻¹⁵. At a computed endpoint a few bits of rounding can
move the gain to either side of one.

```sh
npm test
python3 -m unittest discover -s tests -p 'test_diffusion.py'
rustc --test rust/diffusion.rs -o /tmp/mathkit-diffusion && /tmp/mathkit-diffusion
julia tests/diffusion.jl
mathics -q -f tests/diffusion.wl
python3 symbolic/diffusion.py
lean lean/Diffusion.lean
```

[Lean checks in this kit](../lean/Diffusion.lean) cover folding frequency
indices into the half-grid and rewriting an Euler update as multiplication
by the gain. The theorem `two_cell_exchange` checks the two-cell step at
the limit. The theorem `scaled_stencil` checks the algebra of evaluating
the update at a quarter of its size and restoring the scale. The theorems
`heun_nested` and `rk4_nested` check the nested polynomial evaluations.
For example, scaling by 1/24 before forming the fourth power gives a
representable RK4 gain at x = 2 × 10⁷⁷, where x⁴ alone would overflow.

### Numerical range

The factor 4 belongs with the sine squared when computing a rate. For
three cells it gives 3 at either non-zero mode. With D = 5 × 10³⁰⁷ and
h = 1, the rate 1.5 × 10³⁰⁸ fits in binary64 even though 4D overflows.
For two cells both neighbours are the other cell. At the stability limit
the cells exchange values, since Δt D/h² = 1/2. Tests use D = h = 10⁻²⁰⁰
and D = h = 10²⁰⁰ in consistent units. Forming Δt D first would lose
the exchange in both cases. The rate, limiting step and gain checks
allow 2 × 10⁻¹⁵ relative error for these cases.

The floating-point implementations require each axis coefficient D/h²
and the limiting step to be positive and finite. A non-zero mode with
an unresolved rate contribution can be rejected. The exact identities
give no bound on round-off in nearly cancelling temperature changes.
