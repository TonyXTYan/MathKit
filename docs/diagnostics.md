# Finite-time dynamics diagnostics

These functions operate on maps, sample vectors and scalar parameter
sweeps. State the sampling interval, units and coordinate scaling when
comparing results. A positive finite-time growth rate, an unmatched
period or a single two-radius slope cannot establish chaos.

## Tangent growth

```js
import { lyapunov } from './js/dynamical-systems/index.js';

const map = ([x, y]) => [2*x, y/2];
const tangent = (state, [a, b]) => [2*a, b/2];
const g = lyapunov(map, tangent, [0, 0], [1, 1], 1200, 2, 30);
```

For `lyapunov(map, tangent, x, u, steps, dt, burn)`, give a nonzero
direction $u$ and positive time `dt` per application of the map. The algorithm
normalises $u$, evaluates $w = D\phi(x) u$, with $D\phi$ the derivative of the map, at the **old** state using
`tangent(x, u)`, sets $u = w/\lVert w\rVert$ and advances $x$. It repeats for `burn + steps`
iterations. The returned `exponent` is the sum of $\log \lVert w\rVert$ over the final
steps divided by `steps` times `dt`. The result also gives the final `state` and
unit `direction`. A zero tangent image has no next direction and raises
an error. Default `dt` is one map iteration and `burn` is zero.

In the example, the origin is a fixed point. The expanding direction has
a growth rate of $\log(2)/2$ per time unit. After 30 discarded steps the
ratio of the second component to the first is $4^{-30}$. The JavaScript test
checks the subsequent estimate within $10^{-12}$ even though the unscaled
stretch $2^{1200}$ exceeds double precision. Starting along the other eigenvector
gives a negative rate. A single direction need not find the largest exponent.

For sampled flows use a fixed-duration evolution as the map. Differentiate
that map or evolve its variational equations over the same interval.
Discontinuous events need their own derivative treatment. Compare several
sampling intervals, burn lengths and integration tolerances.

## Parameter sweeps and periods

```js
import { bifurcationSweep, detectPeriod } from './js/dynamical-systems/index.js';

const rows = bifurcationSweep((r, x) => r*x*(1-x), [2.9, 3.2, 3.5], 0.2, 1000, 48);
const periods = rows.map(row => detectPeriod(row, 16, 1e-8)); // [1, 2, 4]
```

`bifurcationSweep(map, parameters, x0, burn, keep)` restarts the scalar
map at `x0` for each parameter. Each row contains iterates `burn + 1` through
`burn + keep`. `detectPeriod(values, maxPeriod, tolerance)` scans lags in
ascending order. At each lag $p$, three complete cycles must fit, and the
last $2p$ samples must match the preceding values $p$ places back within the
absolute tolerance. Zero means no match. Slow transients and finite
precision can both give spurious matches. The tests include an exact
alternating sequence and verify that two cycles alone are insufficient.

## Sections and recurrence

```js
import { poincareSection, recurrenceStats } from './js/dynamical-systems/index.js';

const crossings = poincareSection([[-1,0], [0,1], [1,2], [-1,4]], 0, 0, 0);
const returns = crossings.slice(1).map((row, i) => [crossings[i][1], row[1]]);
const stats = recurrenceStats([[0], [1], [2], [3]], 1, 2, 0);
```

`poincareSection(points, axis, level, direction)` interpolates the full
state on each segment crossing the coordinate plane at level. Direction
`+1` selects upward crossings, `-1` downward, and `0` either. Segment starts
are excluded and ends included. This counts a touch on arrival and skips
a segment lying in the plane. Include time as a sample column if needed.
Successive section coordinates give return pairs, here $(1, 3)$. Reduce
the sampling interval to resolve crossings hidden between two samples.

`recurrenceStats(points, small, large, skip)` takes two ordered positive
radii. It compares each unordered pair with index difference greater than
skip (default zero) using Euclidean distances. It returns the eligible
`pairs` count and inclusive counts `inner` and `outer` at the two radii.
For the four points above there are six eligible pairs, three at distance
one and two more at distance two. The `dimension` field is the slope
`log(outer/inner) / log(large/small)`, here $\log(5/3)/\log 2$. It is absent
if the inner count vanishes. This estimate requires several radii and
sample sizes to assess a scaling range. The direct search costs quadratic
time in sample count and stores no pair matrix.

## Implementations and checks

- [JavaScript](../js/dynamical-systems/diagnostics.js) exports from
  `@tonyxtyan/mathkit/dynamical-systems`.
- [Python](../python/diagnostics.py), [Julia](../julia/diagnostics.jl)
  (module `Diagnostics`) and [Rust](../rust/diagnostics.rs) use
  `lyapunov`, `bifurcation_sweep`, `detect_period`, `poincare_section`
  and `recurrence_stats`. Pass rows of samples, a matrix in Julia.
  Use one-based axes in Julia and Wolfram Language, zero-based elsewhere.
  Rust takes all arguments explicitly and returns a `Result`.
- [Wolfram Language](../wolfram/Diagnostics.wl) provides `LyapunovGrowth`,
  `BifurcationSweep`, `DetectPeriod`, `PoincareSection` and `RecurrenceStats`.
- [SymPy](../symbolic/diagnostics.py) additionally derives a tangent
  action using `tangent_map(mapping, coordinates)`. Use real column
  vectors and decidable comparisons for section and counting operations.
- [Lean](../lean/Diagnostics.lean) proves how the discarded lengths recover
  the full tangent product, that interpolation reaches the section and
  that the triangle of eligible pairs has the expected count. It also
  checks the repeated-block and correlation-ratio identities.

```sh
node --test tests/dynamical-systems/diagnostics.test.mjs
python3 -m unittest discover -s tests -p 'test_diagnostics.py'
rustc --test rust/diagnostics.rs -o /tmp/mathkit-diag && /tmp/mathkit-diag
julia --startup-file=no tests/diagnostics.jl
wolframscript -file tests/diagnostics.wl
python3 symbolic/diagnostics.py
lean lean/Diagnostics.lean
```
