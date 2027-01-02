# When diffusion grows

Heat spreads and evens out. Yet a computer that takes too long a time step turns a
smooth picture into a growing checkerboard.

In the [lab](../labs/diffusion/), paint something hot and something cold and let it spread. Then
choose **Too long**. A checkerboard comes up out of nothing and soon hides everything. Now
choose **Half**. The checkerboard goes, and the picture underneath has spread
just as it should have. It was never damaged, only hidden: each wave on the grid is multiplied by its own
gain at every step, whatever the other waves do.

The plot beside it shows those gains. Inside the band from $-1$ to $1$ a wave
shrinks or holds. Below $-1$ it flips and grows, and the checkerboard is the first to
get there. The lab draws every second step, so a wave that flips doesn't flicker.
It stops at $10^{12}$, before rounding eats into the picture.

## The puzzle

Even out a hot block in as few steps as you can. Steps at the limit take 32. Long steps are unstable, but they do
most for the broad waves, which are the slow ones. Follow them with short steps, which wipe out what the long
ones blew up. All gains multiply, so the order makes no difference, apart from rounding.
With steps of 0.6, 1, 3 and 9 limits the block can be evened out in 12, for example six, two, two and two of them.
A search through every combination finds none with 11.

This is the idea behind Chebyshev or super time stepping, which chooses the lengths so that the product of the gains
stays as small as possible over the whole range of rates.

## Spatial frequencies

Consider the heat equation with constant diffusivity $D > 0$ and periodic
boundaries. On axis $i$ let $N_i \ge 2$ be the cell count and $h_i > 0$ the spacing.
In the centred approximation, the second derivative is the sum of the values
one step either way, minus twice the centre, divided by $h_i^2$. For a discrete
Fourier mode, a step multiplies the value by $\exp(\pm2\pi i k_i/N_i)$.
The two neighbours contribute $2 \cos(2\pi k_i/N_i)$ times the centre. Thus the
amplitude obeys $a' = -r a$, where

```math
r(k) = 4 D \sum_i \frac{\sin^2(\pi k_i/N_i)}{h_i^2} , \qquad 0 \le k_i < N_i .
```

The frequency nearest half a cycle per cell maximises each term. One maximum
therefore uses $k_i = \lfloor N_i/2\rfloor$ on every axis. On an odd axis the reflected
index gives the same value and the sine squared is strictly less than one.
The spatial operator is diagonal in the orthonormal Fourier basis. Forward
Euler multiplies each coefficient by $1 - \Delta t r$, so for $\Delta t \ge 0$ the discrete
Euclidean norm never increases for any initial field precisely when
$\Delta t \le 2 / \max r$. The zero mode has gain one throughout.

This is a sharp stability test for the specified discretisation. It says
nothing about accuracy at the limit, positivity of individual cells or
stability for spatially varying diffusivity.

## JavaScript

```js
import { periodicDiffusion, diffusionGain } from './js/numerical-analysis/index.js';

const grid = periodicDiffusion([8, 6], [1, 1], 1);
grid.fastest;                                  // [4, 3]
grid.maxRate;                                  // 8 per second
grid.maxStep;                                  // 0.25 seconds
diffusionGain(grid.rate([4, 3]), grid.maxStep); // -1
```

To follow the values themselves, take the steps.

```js
import { eulerDiffusion } from './js/numerical-analysis/index.js';

// Values, shape, spacing, diffusivity, step and number of steps.
eulerDiffusion([1, 0, 0, 0], [4], [1], 1, 0.25, 2); // Float64Array [0.375, 0.25, 0.125, 0.25]
```

The cells of a grid come in one list, with the last axis running fastest. `eulerDiffusion` takes unstable steps too,
since showing them is the point, and refuses a result that overflows.

Use arrays with one entry per axis. In SI units give metres and $\text{m}^2/\text{s}$.
The [implementation](../js/numerical-analysis/diffusion.js) rejects invalid
indices, non-positive spacings and unresolved rate scales.
Near the limit, rounding a computed step can change the sign of a stability
comparison. Leave a safety margin in applications.

The [tests](../tests/numerical-analysis/diffusion.test.mjs) enumerate all
modes on grids of one to four dimensions. They apply the spatial stencil to
cosines at the origin and compare rates within $3 \times 10^{-14}$ in the tested units.
They also check the exact sign reversal on an even grid. The values after several
Euler steps are compared with the gain of each wave in one to three dimensions, below and above the limit.
Both counts of the puzzle, 32 and 12, are in the tests too.

## Lean proof

The [periodic diffusion proof](https://github.com/TonyXTYan/physlib_MathematicalPhysics/blob/bd0f50a61a63b58cfa1fb721299f049064edbb13/PhyslibMathematicalPhysics/NumericalAnalysis/PeriodicDiffusion.lean)
derives the stencil on a cosine, locates a fastest mode on every axis
and proves the sharp modal bound in `stable_iff`. The theorem
`gain_at_limit` explains the persistent sign flip. These results use
exact real arithmetic. The JavaScript tests cover rounding separately.

## Other backends

The following implementations compute the spectrum and the signed gain.
The field update `eulerDiffusion` is available in JavaScript. Use one entry
per axis and number modes from zero in every language. Cell counts must
be integers from 2 to $2^{53} - 1$.

[Python](../python/diffusion.py), [Rust](../rust/diffusion.rs) and
[Julia](../julia/diffusion.jl) use `periodic_diffusion` and `diffusion_gain`.
The fields are `fastest`, `max_rate` and `max_step`. Evaluate a decay rate
with `grid.rate(mode)`. In Rust pass slices, then check the returned `Result`.
Python raises `ValueError` and Julia raises `ArgumentError` for invalid inputs.

```python
from python.diffusion import periodic_diffusion, diffusion_gain

grid = periodic_diffusion([5, 4], [1, 0.5], 1)
assert grid.fastest == (2, 2)
assert grid.rate((2, 2)) == grid.rate((3, 2))
assert diffusion_gain(grid.max_rate, 1.01 * grid.max_step) < -1
```

In [Wolfram Language](../wolfram/Diffusion.wl), call
`g = PeriodicDiffusion[{8,6},{1,1},1]`, then
`DiffusionGain[g["rate"][{4,3}], g["maxStep"]]`. The other association
keys are `"fastest"` and `"maxRate"`. Invalid inputs return `$Failed`.
The example checks run under Mathics, independently of a Wolfram installation.

## Checks

The [Python tests](../tests/test_diffusion.py) enumerate every mode of grids
in one to four dimensions. They apply the stencil to cosines at the origin
and compare rates within $3 \times 10^{-14}$ in the tested units. Rust, [Julia](../tests/diffusion.jl)
and [Wolfram Language](../tests/diffusion.wl) include the mixed 5 by 4 case
and check the same sign reversal on the 8 by 6 grid. The [SymPy check](../symbolic/diffusion.py)
constructs the periodic stencil matrices for 2 through 6 cells and compares
their exact characteristic polynomials with the predicted spectra.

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
the update at a quarter of its size and restoring the scale.

### Numerical range

The factor 4 belongs with the sine squared when computing a rate. For
three cells it gives 3 at either non-zero mode. With $D = 5 \times 10^{307}$ and
$h = 1$, the rate $1.5 \times 10^{308}$ fits in binary64 even though $4D$ overflows.
For two cells both neighbours are the other cell. At the stability limit
the cells exchange values, since $\Delta t D/h^2 = 1/2$. Tests use $D = h = 10^{-200}$
and $D = h = 10^{200}$ in consistent units. Forming $\Delta t D$ first would lose
the exchange in both cases. The rate, limiting step and gain checks
allow $2 \times 10^{-15}$ relative error for these cases.

The floating-point implementations require each axis coefficient $D/h^2$
and the limiting step to be positive and finite. A non-zero mode with
an unresolved rate contribution can be rejected. The exact identities
give no bound on round-off in nearly cancelling temperature changes.
