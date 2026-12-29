import test from 'node:test';
import assert from 'node:assert/strict';
import { periodicDiffusion, diffusionGain } from '@tonyxtyan/mathkit/numerical-analysis';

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
