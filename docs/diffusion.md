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
