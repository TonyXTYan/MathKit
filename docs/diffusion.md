# When diffusion grows

Start with a wave on a periodic grid. A heat equation should smooth it out.
Why can a computer give a growing wave instead?

In the [lab](../labs/diffusion/), choose **At limit** and **Next step**.
The shortest wave turns upside down at every step. Choose **Above** and step
again. The alternating peaks get taller, while a constant temperature stays put.
The vertical axes show values relative to a unit initial peak, with a common
scale that expands as needed. The dashed trace is the starting profile.
The horizontal axis counts cells, with the first cell repeated on the right.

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

Use arrays with one entry per axis. In SI units give metres and m²/s.
The [implementation](../js/numerical-analysis/diffusion.js) rejects invalid
indices, non-positive spacings and unresolved rate scales. The lab evaluates
the fastest gain directly from the step fraction to represent equality exactly.
Near the limit, rounding a computed step can change the sign of a stability
comparison. Leave a safety margin in applications.

The [tests](../tests/numerical-analysis/diffusion.test.mjs) enumerate all
modes on grids of one to four dimensions. They apply the spatial stencil to
cosines at the origin and compare rates within 3 × 10⁻¹⁴ in the tested units.
They also check the exact sign reversal on an even grid.

## Lean proof

The [periodic diffusion proof](https://github.com/TonyXTYan/physlib_MathematicalPhysics/blob/bd0f50a61a63b58cfa1fb721299f049064edbb13/PhyslibMathematicalPhysics/NumericalAnalysis/PeriodicDiffusion.lean)
derives the stencil on a cosine, locates a fastest mode on every axis
and proves the sharp modal bound in `stable_iff`. The theorem
`gain_at_limit` explains the persistent sign flip. These results use
exact real arithmetic. The JavaScript tests cover rounding separately.
