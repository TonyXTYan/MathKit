import assert from 'node:assert/strict';
import test from 'node:test';
import { eulerStep, heunStep, ralstonStep, integrateAdaptive } from '@tonyxtyan/mathkit/numerical-analysis';

const field = (t, [x, v]) => [v, t - x];
const exact = [1 + Math.cos(1) - Math.sin(1), 1 - Math.sin(1) - Math.cos(1)];
const distance = ([x, v], [a, b]) => Math.hypot(x - a, v - b);

test('Euler, Heun and Ralston sample quadratic forcing at different times', () => {
  for (const [step, value] of [[eulerStep, 0], [heunStep, 1/2], [ralstonStep, 1/3]]) {
    const initial = [0, 0];
    const y = step(t => [t*t, 2], 0, initial, 1);
    assert.ok(distance(y, [value, 2]) < 1e-15);
    assert.deepEqual(initial, [0, 0]);
    assert.deepEqual(step(assert.fail, 0, initial, 0), initial);
    assert.throws(() => step(() => [2], 0, initial, 1), RangeError);
    assert.throws(() => step(field, 1e30, initial, 1), RangeError);
  }
});

// Coefficients after degree five of the stability polynomial at z=1, checked in SymPy.
for (const [method, tail] of [['dopri5', 1/600], ['rkf45', 1/2080], ['bs', 1/720 + 1/8640]]) {
  test(`${method} advances with the high-order state`, () => {
    const r = integrateAdaptive((t, y) => y, 0, [1], 1, { method, atol: 1, rtol: 0 });
    assert.equal(r.accepted, 1);
    assert.equal(r.rejected, 0);
    assert.ok(Math.abs(r.state[0] - (163/60 + tail)) < 3e-15);
  });

  test(`${method} retries the driven oscillator and reaches both endpoints`, () => {
    const opts = { method, atol: 1e-12, rtol: 1e-10, initialStep: 2 };
    const r = integrateAdaptive(field, 0, [1, 0], 1, opts);
    assert.ok(r.accepted > 1 && r.rejected > 0);
    assert.equal(r.time, 1);
    assert.ok(distance(r.state, exact) < 1e-10);
    const back = integrateAdaptive(field, 1, r.state, 0, opts);
    assert.equal(back.time, 0);
    assert.ok(distance(back.state, [1, 0]) < 1e-10);
    assert.throws(() => integrateAdaptive(field, 0, [1, 0], 1, { ...opts, maxSteps: 1 }), /limit/);
  });

  test(`${method} clips the last step and protects inputs even if the callback reuses a buffer`, () => {
    const y = new Float64Array([0, 0]), buffer = new Float64Array(2);
    const r = integrateAdaptive((t, p) => {
      p.fill(NaN);
      buffer.set([t*t, 1]);
      return buffer;
    }, 0, y, 1, { method, initialStep: 0.3 });
    assert.deepEqual([...y], [0, 0]);
    assert.equal(r.time, 1);
    assert.equal(r.accepted, 2);
    assert.ok(distance(r.state, [1/3, 1]) < 1e-14);
    for (const bad of [() => [], () => [NaN, 2], () => [1]]) {
      assert.throws(() => integrateAdaptive(bad, 0, y, 1, { method }), RangeError);
    }
  });
}

test('empty intervals skip the callback and invalid options or stalled times fail', () => {
  assert.deepEqual(integrateAdaptive(assert.fail, 2, [0], 2), { time: 2, state: [0], accepted: 0, rejected: 0 });
  for (const options of [{ method: 'x' }, { rtol: -1 }, { atol: 0 }, { atol: Infinity }, { maxSteps: 1.5 },
    { initialStep: 0 }, { initialStep: 1e-30 }, { initialStep: 2e-16 }, { steps: 2 }]) {
    assert.throws(() => integrateAdaptive(field, 1, [1, 0], 2, options));
  }
  assert.throws(() => integrateAdaptive(field, 0, [NaN, 0], 1), RangeError);
  assert.throws(() => integrateAdaptive(field, 0, [1, 0], Infinity), RangeError);
});
