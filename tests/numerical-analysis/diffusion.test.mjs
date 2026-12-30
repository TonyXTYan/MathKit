import test from 'node:test';
import assert from 'node:assert/strict';
import {
  periodicDiffusion, diffusionGain, diffusionStepLimit, eulerDiffusion,
  heunStep, rk4Step, stabilityResponse
} from '@tonyxtyan/mathkit/numerical-analysis';

test('the sharp bound agrees with all modes of rectangular odd and even grids', () => {
  for (const shape of [[2], [7], [6, 7], [5, 4, 3], [2, 3, 4, 5]]) {
    const h = shape.map((_, i) => 0.5 + i / 3);
    const grid = periodicDiffusion(shape, h, 1.3);
    let maximum = 0;
    function visit(k) {
      if (k.length < shape.length) {
        for (let j = 0; j < shape[k.length]; j++) visit([...k, j]);
        return;
      }
      // Apply the stencil at the origin of a unit cosine wave.
      const rate = k.reduce((s, j, i) =>
        s + 1.3 * (2 - 2 * Math.cos(2 * Math.PI * j / shape[i])) / h[i] ** 2, 0);
      assert.ok(Math.abs(rate - grid.rate(k)) < 3e-14);
      assert.ok(Math.abs(diffusionGain(grid.rate(k), grid.maxStep)) <= 1 + 1e-15);
      maximum = Math.max(maximum, rate);
    }
    visit([]);
    assert.ok(Math.abs(maximum - grid.maxRate) < 3e-14);
    assert.equal(grid.rate(grid.fastest), grid.maxRate);
    assert.ok(diffusionGain(grid.maxRate, grid.maxStep * 1.00001) < -1);
  }
});

test('at the even-grid limit a constant persists and a checkerboard flips', () => {
  const g = periodicDiffusion([8], [1], 1);
  assert.equal(g.maxStep, 0.5);
  assert.equal(diffusionGain(g.rate([0]), g.maxStep), 1);
  assert.equal(diffusionGain(g.rate([4]), g.maxStep), -1);
  assert.equal(diffusionGain(g.maxRate, g.maxStep / 2), 0);
  assert.ok(periodicDiffusion([7], [1], 1).maxStep > g.maxStep);
});

test('bad grids, modes and unrepresentable products fail', () => {
  for (const [shape, h, d] of [[[], [], 1], [[1], [1], 1], [[3.2], [1], 1], [[3], [], 1],
    [[3], [0], 1], [[3], [1], -1], [[2], [Number.MIN_VALUE], 1]]) {
    assert.throws(() => periodicDiffusion(shape, h, d), RangeError);
  }
  const grid = periodicDiffusion([4], [1], 1);
  for (const k of [[-1], [4], [1.5], []]) assert.throws(() => grid.rate(k), RangeError);
  for (const step of [-1, '1', Infinity, NaN, 1e308]) assert.throws(() => diffusionGain(4, step), RangeError);
});

// The cosine wave with k[i] turns along axis i, cell by cell with the last axis running fastest.
function wave(shape, k, phase) {
  const cells = shape.reduce((a, b) => a * b, 1);
  return Array.from({ length: cells }, (_, at) => {
    let angle = phase;
    for (let i = shape.length - 1; i >= 0; i--) {
      angle += 2 * Math.PI * k[i] * (at % shape[i]) / shape[i];
      at = Math.floor(at / shape[i]);
    }
    return Math.cos(angle);
  });
}
const apart = (a, b) => Math.max(...a.map((x, j) => Math.abs(x - b[j])));
const sum = (a) => a.reduce((x, y) => x + y, 0);

test('Euler steps multiply each wave by its gain in one to three dimensions, below and above the limit', () => {
  for (const shape of [[2], [9], [5, 4], [2, 7], [3, 4, 5]]) {
    const h = shape.map((_, i) => 0.7 + i / 4), D = 1.3, grid = periodicDiffusion(shape, h, D);
    for (const k of [shape.map(() => 0), shape.map(() => 1), grid.fastest, shape.map((n, i) => (i ? 1 : n - 1))]) {
      const start = wave(shape, k, 0.4);
      for (const fraction of [0, 0.5, 1, 1.2]) {
        const step = fraction * grid.maxStep, gain = diffusionGain(grid.rate(k), step) ** 6;
        assert.ok(apart(eulerDiffusion(start, shape, h, D, step, 6), start.map((a) => a * gain)) < 1e-12);
      }
    }
  }
});

test('Euler steps keep the total heat, and a stable one makes no new extremes on an even sheet', () => {
  const shape = [16, 10], h = [1, 1], { maxStep } = periodicDiffusion(shape, h, 1);
  const spot = Array.from({ length: 160 }, (_, at) => Number(Math.floor(at / 10) < 5 && at % 10 < 5));
  for (const n of [1, 10, 40]) {
    const below = eulerDiffusion(spot, shape, h, 1, 0.95 * maxStep, n), above = eulerDiffusion(spot, shape, h, 1, 1.05 * maxStep, n);
    assert.ok(Math.abs(sum(below) - 25) < 1e-12 && Math.abs(sum(above) - 25) < 1e-11);
    assert.ok(Math.min(...below) >= 0 && Math.max(...below) <= 1);
  }
  // Seen as a checkerboard, the spot starts at 1/160 and grows by 1.1 a step.
  const late = eulerDiffusion(spot, shape, h, 1, 1.05 * maxStep, 60);
  assert.ok(Math.abs(late.reduce((x, a, at) => x + a * (-1) ** (Math.floor(at / 10) + at % 10), 0) / 160 - 1.1 ** 60 / 160) < 1e-9);
});

test('long steps can be undone by short ones, in any order, and beat steps at the limit', () => {
  const shape = [16, 10], h = [1, 1], { maxStep } = periodicDiffusion(shape, h, 1);
  const start = Array.from({ length: 160 }, (_, at) => Number(at % 16 >= 3 && at % 16 < 8 && Math.floor(at / 16) >= 2 && Math.floor(at / 16) < 7));
  const run = (steps) => steps.reduce((now, s) => eulerDiffusion(now, [10, 16], h, 1, s * maxStep), start);
  const uneven = (now) => Math.max(...now.map((a) => Math.abs(a - 25 / 160)));
  // Six short, two at the limit, two of three limits and two of nine: the fewest that the lab's puzzle takes.
  const steps = [9, 0.6, 0.6, 3, 0.6, 1, 0.6, 9, 0.6, 0.6, 3, 1];
  assert.ok(uneven(run(steps.slice(0, 1))) > 1);
  assert.ok(uneven(run(steps)) < 0.1);
  assert.ok(apart(run(steps), run([...steps].sort())) < 1e-11);
  assert.ok(uneven(run(Array(31).fill(1))) > 0.1 && uneven(run(Array(32).fill(1))) < 0.1);
});

test('bad values, steps, counts, sizes and overflow fail, and a step may write in place', () => {
  for (const values of [[1], [1, NaN], [1, 2, 3]]) assert.throws(() => eulerDiffusion(values, [2], [1], 1, 0.1), RangeError);
  for (const [step, count] of [[-1, 1], [NaN, 1], [0.1, -1], [0.1, 1.5]]) assert.throws(() => eulerDiffusion([1, 0], [2], [1], 1, step, count), RangeError);
  assert.throws(() => eulerDiffusion([1, 0], [2], [1], 1, 100, 1000), RangeError);
  const sheet = Float64Array.of(1, 0, 0, 0);
  assert.equal(eulerDiffusion(sheet, [4], [1], 1, 0.25, 2, sheet), sheet);
  assert.deepEqual([...sheet], [0.375, 0.25, 0.125, 0.25]);
});

test('extreme units preserve the spectrum and the two-cell exchange at the limit', () => {
  // For N=3 the maximum is 3D/h², even if 4D/h² would overflow.
  const odd = periodicDiffusion([3], [1], 5e307);
  assert.ok(Math.abs(odd.maxRate / 1.5e308 - 1) < 2e-15);
  assert.equal(odd.rate([1]), odd.rate([2]));
  assert.ok(Math.abs(diffusionGain(odd.maxRate, odd.maxStep) + 1) < 2e-15);
  for (const scale of [1e-200, 1e200]) {
    const grid = periodicDiffusion([2], [scale], scale);
    assert.ok(Math.abs(grid.maxStep / (scale / 2) - 1) < 2e-15);
    const swapped = eulerDiffusion([1, 0], [2], [scale], scale, grid.maxStep);
    assert.ok(apart(swapped, [0, 1]) < 2e-15);
  }
});

test('a finite Euler update can survive an unrepresentable intermediate', () => {
  for (const a of [-1e308, 1e308]) {
    assert.deepEqual([...eulerDiffusion([1e308, a], [2], [1], 1, 0.5)], [a, 1e308]);
  }
  // The two neighbours coincide. The initially empty cell receives 2 dt D u / h².
  const tiny = eulerDiffusion([1e300, 0], [2], [1], 1e-200, 1e-200);
  assert.ok(Math.abs(tiny[1] / 2e-100 - 1) < 2e-15);
  const large = eulerDiffusion([1e-300, 0], [2], [1], 1e200, 1e200);
  assert.ok(Math.abs(large[1] / 2e100 - 1) < 2e-15);
});

test('Heun and RK4 gains match the actual stages on either side of the sharp step', () => {
  for (const n of [2, 3, 5, 8, 13]) {
    const g = periodicDiffusion([n], [0.5], 1.3);
    assert.equal(diffusionStepLimit(g.maxRate), g.maxStep);
    assert.equal(diffusionStepLimit(g.maxRate, 'heun'), g.maxStep);
    for (const [name, step] of [['heun', heunStep], ['rk4', rk4Step]]) {
      const limit = diffusionStepLimit(g.maxRate, name);
      assert.ok(Math.abs(diffusionGain(g.maxRate, limit, name) - 1) < 3e-15);
      assert.equal(diffusionGain(0, limit, name), 1);
      for (const factor of [0, 0.5, 0.999, 1, 1.001]) {
        const dt = factor * limit;
        for (let k = 0; k < n; k++) {
          const r = g.rate([k]);
          const actual = diffusionGain(r, dt, name);
          const target = stabilityResponse(step, -r * dt).real;
          assert.ok(Math.abs(actual - target) < 3e-15);
          if (factor <= 1) assert.ok(0 < actual && actual <= 1 + 3e-15);
        }
      }
      assert.ok(diffusionGain(g.maxRate, 0.999 * limit, name) < 1);
      assert.ok(diffusionGain(g.maxRate, 1.001 * limit, name) > 1);
    }
  }
});

test('method names, limits and higher order gains must be resolved', () => {
  for (const name of ['implicit', '', 4, null]) {
    assert.throws(() => diffusionStepLimit(1, name), RangeError);
    assert.throws(() => diffusionGain(1, 1, name), RangeError);
  }
  for (const r of [0, -1, NaN, Infinity, Number.MIN_VALUE]) {
    assert.throws(() => diffusionStepLimit(r, 'rk4'), RangeError);
  }
  for (const name of ['heun', 'rk4']) {
    assert.throws(() => diffusionGain(1e200, 1, name), RangeError);
    const dt = diffusionStepLimit(1.5e308, name);
    assert.ok(Math.abs(diffusionGain(1.5e308, dt, name) - 1) < 3e-15);
  }
  // The gain fits in binary64 even though x⁴ itself overflows.
  assert.ok(Math.abs(diffusionGain(2e77, 1, 'rk4') / (1e308 / 1.5) - 1) < 2e-15);
});
