# When diffusion grows

Heat spreads and evens out. Why can a computer show a warm spot breaking into
a sawtooth of hot and cold cells instead?

In the [lab](../labs/diffusion/), play the warm spot with **Just below**, then with
**Just above**. At first the two look alike. Then the long step brings up a wave that
alternates from cell to cell, and it grows until it hides the heat. The mean
temperature stays put throughout. The dashed line solves the same grid with exact time.

The lower plot gives the reason before you play. Every wave that fits the ring is
multiplied by its own gain at each step. Inside the band from −1 to 1 it shrinks or
holds. Below −1 it flips and grows. The shortest wave leaves the band first.

Drag across the upper plot to draw a start of your own. A start may hold none of the
growing waves. With eight cells and a hot half, the step can be 5% too long and nothing goes
wrong in exact arithmetic. Rounding can still set the growth off.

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

To follow the values themselves on one periodic axis, compare the two functions below.

```js
import { eulerDiffusion, exactDiffusion } from './js/numerical-analysis/index.js';

// Values, spacing, diffusivity, step and number of steps.
eulerDiffusion([1, 0, 0, 0], 1, 1, 0.25, 2); // [0.375, 0.25, 0.125, 0.25]
// The same two half seconds with exact time.
exactDiffusion([1, 0, 0, 0], 1, 1, 0.5);     // ≈ [0.4678, 0.2162, 0.0999, 0.2162]
```

`eulerDiffusion` takes unstable steps too, since showing them is the point. It refuses a
result that overflows. `exactDiffusion` fades each wave by exp(−r t) and takes a time
proportional to the square of the number of cells.

Use arrays with one entry per axis. In SI units give metres and m²/s.
The [implementation](../js/numerical-analysis/diffusion.js) rejects invalid
indices, non-positive spacings and unresolved rate scales. The lab evaluates
the fastest gain directly from the step fraction to represent equality exactly.
Near the limit, rounding a computed step can change the sign of a stability
comparison. Leave a safety margin in applications.

The [tests](../tests/numerical-analysis/diffusion.test.mjs) enumerate all
modes on grids of one to four dimensions. They apply the spatial stencil to
cosines at the origin and compare rates within 3 × 10⁻¹⁴ in the tested units.
They also check the exact sign reversal on an even grid. The values after several
Euler steps are compared with the gain of each wave, below and above the limit, and
the exact values with the limit of short steps.

## Lean proof

The [periodic diffusion proof](https://github.com/TonyXTYan/physlib_MathematicalPhysics/blob/bd0f50a61a63b58cfa1fb721299f049064edbb13/PhyslibMathematicalPhysics/NumericalAnalysis/PeriodicDiffusion.lean)
derives the stencil on a cosine, locates a fastest mode on every axis
and proves the sharp modal bound in `stable_iff`. The theorem
`gain_at_limit` explains the persistent sign flip. These results use
exact real arithmetic. The JavaScript tests cover rounding separately.
