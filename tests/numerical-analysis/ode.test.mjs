import assert from 'node:assert/strict';
import test from 'node:test';
import { midpointStep, rk4Step } from '@tonyxtyan/mathkit/numerical-analysis';

const oscillator = (t, [x, v]) => [v, t - x];

function error(step, n) {
  let y = [1, 0];
  for (let i = 0; i < n; i++) y = step(oscillator, i / n, y, 1 / n);
  // x″ + x = t with x(0) = 1 and x′(0) = 0 gives x(t) = t + cos t − sin t.
  return Math.hypot(y[0] - (1 + Math.cos(1) - Math.sin(1)), y[1] - (1 - Math.sin(1) - Math.cos(1)));
}

for (const [step, order, reference, bound] of [
  [midpointStep, 2, [0.995, -0.095], 6e-4],
  [rk4Step, 4, [0.9951708333333333, -0.0948375], 8e-8],
]) {
  test(`${step.name} resolves time-dependent forcing and has global order ${order}`, () => {
    const y = step(oscillator, 0, [1, 0], 0.1);
    y.forEach((x, i) => assert.ok(Math.abs(x - reference[i]) < 1e-15));
    const fine = error(step, 20);
    assert.ok(fine < bound);
    assert.ok(Math.abs(error(step, 10) / fine / 2 ** order - 1) < 0.01);
  });

  test(`${step.name} integrates y′ = y² backwards to y(−1) = 1/2`, () => {
    let y = [1];
    for (let i = 0; i < 20; i++) y = step((t, [x]) => [x * x], -i / 20, y, -1 / 20);
    assert.ok(Math.abs(y[0] - 0.5) < (order === 2 ? 3e-4 : 2e-8));
  });

  test(`${step.name} protects the input and snapshots the callback's work array`, () => {
    const y = new Float64Array([1, 0]);
    const buffer = new Float64Array(2);
    const result = step((t, point) => {
      buffer.set(oscillator(t, point));
      point.fill(NaN);
      return buffer;
    }, 0, y, 0.1);
    assert.deepEqual(result, step(oscillator, 0, [1, 0], 0.1));
    assert.deepEqual([...y], [1, 0]);
    assert.deepEqual(step(assert.fail, 0, y, 0), [1, 0]);
  });

  test(`${step.name} rejects invalid states, slopes, times and stage overflow`, () => {
    for (const bad of [[], Array(2), [NaN, 0], [0, '1'], null]) {
      assert.throws(() => step(oscillator, 0, bad, 1), RangeError);
      assert.throws(() => step(() => bad, 0, [1], 1), RangeError);
    }
    assert.throws(() => step(() => [1, 2], 0, [1], 1), RangeError);
    assert.throws(() => step(t => [t === 0 ? 0 : Infinity], 0, [1], 1), RangeError);
    assert.throws(() => step(() => [Number.MAX_VALUE], 0, [1], 4), RangeError);
    assert.throws(() => step(oscillator, 0, [1, 0], NaN), RangeError);
    assert.throws(() => step(oscillator, Infinity, [1, 0], 1), RangeError);
    assert.throws(() => step(oscillator, 1e20, [1, 0], 1), RangeError);
    assert.throws(() => step(null, 0, [1], 1), TypeError);
  });
}
