import assert from 'node:assert/strict';
import test from 'node:test';
import {
  symplecticEulerKickStep, symplecticEulerDriftStep, velocityVerletStep, positionVerletStep,
  ruth3Step, yoshida4Step, yoshida6Step,
} from '../../js/numerical-analysis/symplectic.js';

const methods = [
  [symplecticEulerKickStep, 1, 0.04], [symplecticEulerDriftStep, 1, 0.04],
  [velocityVerletStep, 2, 5e-4], [positionVerletStep, 2, 5e-4],
  [ruth3Step, 3, 6e-6], [yoshida4Step, 4, 5e-7], [yoshida6Step, 6, 3e-10],
];
const near = (a, b) => assert.ok(Math.abs(a - b) < 1e-13, `${a} differs from ${b}`);

test('unit oscillator distinguishes the two Euler and two leapfrog orderings', () => {
  for (const [step, q, p] of [
    [symplecticEulerKickStep, 0.96, -0.2], [symplecticEulerDriftStep, 1, -0.2],
    [velocityVerletStep, 0.98, -0.198], [positionVerletStep, 0.98, -0.2],
  ]) {
    const s = step(p => p, ([x]) => [-x], [1], [0], 0.2);
    near(s.q[0], q);
    near(s.p[0], p);
  }
});

test('order on a non-quadratic Hamiltonian H = exp(p) + exp(q)', () => {
  // q = t − log(cosh t), p = −t − log(cosh t).
  const drift = ([p]) => [Math.exp(p)], kick = ([q]) => [-Math.exp(q)];
  function error(step, n) {
    let s = { q: [0], p: [0] };
    for (let i = 0; i < n; i++) s = step(drift, kick, s.q, s.p, 1 / n);
    const a = Math.log(Math.cosh(1));
    return Math.hypot(s.q[0] - (1 - a), s.p[0] - (-1 - a));
  }
  for (const [step, order, bound] of methods) {
    const fine = error(step, 20);
    assert.ok(fine < bound);
    nearRatio(error(step, 10) / fine, 2 ** order);
  }
  function nearRatio(actual, expected) {
    assert.ok(Math.abs(actual / expected - 1) < 0.03, `${actual} differs from ${expected}`);
  }
});

test('coupled linear steps preserve the canonical two-form and symmetric steps reverse', () => {
  const drift = ([u, v]) => [u + 2 * v, 2 * u + 5 * v];
  const kick = ([x, y]) => [-2 * x + y, x - 2 * y];
  const form = (a, b) => a.q.reduce((sum, q, i) => sum + q * b.p[i] - a.p[i] * b.q[i], 0);
  const a = { q: [1, 2], p: [0.3, 0.5] }, b = { q: [0, 1], p: [1, -2] };
  for (const [step, order] of methods) {
    const x = step(drift, kick, a.q, a.p, 0.1);
    const y = step(drift, kick, b.q, b.p, 0.1);
    near(form(x, y), form(a, b));
    if (order % 2) continue;
    const back = step(drift, kick, x.q, x.p, -0.1);
    for (const key of ['q', 'p']) back[key].forEach((v, i) => near(v, a[key][i]));
  }
});

test('zero steps, reusable callback buffers, callback side effects and kick counts', () => {
  const unused = () => assert.fail('unexpected evaluation');
  const initial = new Float64Array([1]);
  const zero = velocityVerletStep(unused, unused, initial, [0], 0);
  assert.deepEqual(zero, { q: [1], p: [0] });
  const buffer = new Float64Array(1);
  for (const [step, count] of [[velocityVerletStep, 2], [yoshida4Step, 4], [yoshida6Step, 10]]) {
    let calls = 0;
    const result = step(p => p, q => {
      calls++;
      buffer[0] = -q[0];
      q[0] = 0;
      return buffer;
    }, initial, [0], 0.1);
    const reference = step(p => p, ([q]) => [-q], [1], [0], 0.1);
    assert.deepEqual(result, reference);
    assert.equal(calls, count);
    assert.equal(initial[0], 1);
  }
});

test('invalid states, rates, times and unrepresentable stages are refused', () => {
  const id = x => x;
  for (const [step] of methods) {
    assert.throws(() => step(null, id, [0], [1], 0), TypeError);
    assert.throws(() => step(id, id, [], [], 0), RangeError);
    assert.throws(() => step(id, id, [0], [1, 2], 0), RangeError);
    assert.throws(() => step(id, id, [NaN], [1], 0), RangeError);
    assert.throws(() => step(id, id, [0], [1], Infinity), RangeError);
    assert.throws(() => step(id, () => [], [0], [1], 0.1), RangeError);
    assert.throws(() => step(() => [NaN], id, [0], [1], 0.1), RangeError);
    assert.throws(() => step(id, id, [1e308], [1e308], 10), RangeError);
  }
  assert.throws(() => velocityVerletStep(id, id, [0], [1], Number.MIN_VALUE), RangeError);
});
