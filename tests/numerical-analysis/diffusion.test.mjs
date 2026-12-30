import test from 'node:test';
import assert from 'node:assert/strict';
import { periodicDiffusion, diffusionGain, eulerDiffusion, exactDiffusion } from '@tonyxtyan/mathkit/numerical-analysis';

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

const wave = (n, k, phase) => Array.from({ length: n }, (_, j) => Math.cos(2 * Math.PI * k * j / n + phase));
const apart = (a, b) => Math.max(...a.map((x, j) => Math.abs(x - b[j])));

test('Euler steps on a ring multiply each wave by its gain, below and above the limit', () => {
  for (const n of [2, 3, 8, 9]) {
    const [h, D] = [0.7, 1.3], grid = periodicDiffusion([n], [h], D);
    for (const fraction of [0, 0.5, 1, 1.2]) for (let k = 0; k < n; k++) {
      const start = wave(n, k, 0.4), step = fraction * grid.maxStep;
      const gain = diffusionGain(grid.rate([k]), step) ** 6;
      assert.ok(apart(eulerDiffusion(start, h, D, step, 6), start.map((a) => a * gain)) < 1e-13);
    }
  }
});

test('Euler steps keep the total heat, and a stable one makes no new extremes on an even ring', () => {
  const spot = Array.from({ length: 24 }, (_, j) => Number(Math.abs(j - 12) <= 2));
  const { maxStep } = periodicDiffusion([24], [1], 1);
  const sum = (a) => a.reduce((x, y) => x + y, 0);
  for (const n of [1, 10, 40]) {
    const below = eulerDiffusion(spot, 1, 1, 0.95 * maxStep, n), above = eulerDiffusion(spot, 1, 1, 1.05 * maxStep, n);
    assert.ok(Math.abs(sum(below) - 5) < 1e-12 && Math.abs(sum(above) - 5) < 1e-12);
    assert.ok(Math.min(...below) >= 0 && Math.max(...below) <= 1);
  }
  // The alternating part starts at 1/24 and grows by 1.1 a step.
  const late = eulerDiffusion(spot, 1, 1, 1.05 * maxStep, 40);
  const alternating = late.reduce((x, a, j) => x + a * (-1) ** j, 0) / 24;
  assert.ok(Math.abs(alternating - 1.1 ** 40 / 24) < 1e-12);
  assert.ok(Math.min(...late) < -1);
});

test('exact time fades each wave at its rate, and is the limit of short Euler steps', () => {
  for (const n of [2, 5, 8]) for (let k = 0; k < n; k++) {
    const start = wave(n, k, 0.4), fade = Math.exp(-0.6 * periodicDiffusion([n], [0.7], 1.3).rate([k]));
    assert.ok(apart(exactDiffusion(start, 0.7, 1.3, 0.6), start.map((a) => a * fade)) < 1e-14);
  }
  const start = [1, 0, 0, 0.5, 0, 0, 0], exact = exactDiffusion(start, 1, 1, 1);
  const [coarse, fine] = [500, 1000].map((n) => apart(eulerDiffusion(start, 1, 1, 1 / n, n), exact));
  assert.ok(fine < 1e-3 && Math.abs(coarse / fine - 2) < 0.01); // first order in the step
});

test('bad values, steps, counts and overflow on a ring fail', () => {
  for (const values of [[1], [1, NaN], 'ab', [1, '2']]) {
    assert.throws(() => eulerDiffusion(values, 1, 1, 0.1), RangeError);
    assert.throws(() => exactDiffusion(values, 1, 1, 0.1), RangeError);
  }
  for (const [step, count] of [[-1, 1], [NaN, 1], [0.1, -1], [0.1, 1.5]]) assert.throws(() => eulerDiffusion([1, 0], 1, 1, step, count), RangeError);
  for (const time of [-1, Infinity]) assert.throws(() => exactDiffusion([1, 0], 1, 1, time), RangeError);
  assert.throws(() => eulerDiffusion([1, 0], 1, 1, 100, 1000), RangeError);
});
