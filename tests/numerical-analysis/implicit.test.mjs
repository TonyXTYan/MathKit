import assert from 'node:assert/strict';
import test from 'node:test';
import {
  gradient, jacobian, hessian, newtonSolve, backwardEulerStep, implicitMidpointStep,
  trapezoidalStep, gaussLegendre4Step, radauIIA3Step, bdf2Step,
} from '@tonyxtyan/mathkit/numerical-analysis';

const near = (a, b, tol) => assert.ok(Math.abs(a - b) < tol, `${a} differs from ${b}`);
const methods = [backwardEulerStep, implicitMidpointStep, trapezoidalStep,
  gaussLegendre4Step, radauIIA3Step, bdf2Step];

test('centred differences recover gradient, rectangular Jacobian and symmetric Hessian', () => {
  const f = ([x, y]) => x * y * y;
  const point = [2, 3];
  gradient(f, point).forEach((v, i) => near(v, [9, 12][i], 1e-8));
  const H = hessian(f, point);
  H.flat().forEach((v, i) => near(v, [0, 6, 6, 4][i], 1e-6));
  assert.equal(H[0][1], H[1][0]);
  const J = jacobian(([x]) => [x*x, x**3], [2]);
  near(J[0][0], 4, 1e-8);
  near(J[1][0], 12, 1e-8);
  assert.throws(() => hessian(() => Infinity, point), RangeError);
  assert.throws(() => jacobian(([x]) => x < 0 ? [1] : [1, 2], [0]), RangeError);
});

test('Newton solves a coupled system and damps a large first correction', () => {
  const F = ([x, y]) => [x*x + y - 6, x - y];
  const r = newtonSolve(F, [1, 1]);
  assert.ok(r.residual <= 1e-12 && r.iterations > 0);
  r.root.forEach(v => near(v, 2, 1e-11));
  near(newtonSolve(([x]) => [x*x - 2], [0.01]).root[0], Math.SQRT2, 1e-11);
  assert.equal(newtonSolve(F, [2, 2]).iterations, 0);
  assert.throws(() => newtonSolve(F, [1, 1], {maxIterations: 1}), /limit/);
  assert.throws(() => newtonSolve(F, [1, 1], {tolerance: 0}), RangeError);
  assert.throws(() => newtonSolve(([x]) => [x*x + 1], [0]), /singular/i);
});

test('all methods match the stiff scalar factors at z = −100, even for small states', () => {
  const factors = [1/101, -49/51, -49/51, 9412/10612, -194/10406, 2/203];
  methods.forEach((step, i) => {
    for (const a of [1, 1e-20]) {
      const [z] = step((t, [y]) => [-1000*y], 0, [a], 0.1, [2*a]);
      near(z/a, factors[i], 1e-10);
    }
    near(step(t => [2*t], 0, [0], -1, [1])[0], i === 0 ? 2 : 1, 1e-10);
  });
});

test('step halving for exponential decay confirms orders 1, 2, 2, 4, 3 and 2', () => {
  function error(step, n) {
    const h = 1/n;
    let old = [Math.exp(h)], y = [1];
    for (let i = 0; i < n; i++) [old, y] = [y, step((t, [v]) => [-v], i*h, y, h, old)];
    return Math.abs(y[0] - Math.exp(-1));
  }
  methods.forEach((step, i) => {
    const order = [1, 2, 2, 4, 3, 2][i];
    near(error(step, 8) / error(step, 16) / 2**order, 1, 0.04);
  });
});

test('a nonlinear vector step satisfies its defining equation and protects input', () => {
  const state = [1, 2];
  const [a, b] = backwardEulerStep((t, y) => {
    const [x, v] = y;
    y.fill(NaN);
    return [v, -x*x + t];
  }, 0, state, 0.25);
  near(a, 1 + 0.25*b, 1e-11);
  near(b, 2 + 0.25*(0.25 - a*a), 1e-11);
  assert.deepEqual(state, [1, 2]);
});

test('unusable states, times and stage slopes fail', () => {
  for (const step of methods) {
    assert.deepEqual(step(assert.fail, 1, [2], 0, [2]), [2]);
    assert.throws(() => step(() => [], 1, [2], 1, [2]), RangeError);
    assert.throws(() => step(() => [1], 1e30, [2], 1, [2]), RangeError);
  }
  assert.throws(() => bdf2Step(() => [1], 0, [1], 1, []), RangeError);
});

test('Newton reuses the residual size when computing a centred Jacobian', () => {
  // One update from s stages in two dimensions costs s(1 + 4s + 1) calls.
  // Midpoint and Gauss also evaluate output slopes. Trapezoidal needs the initial slope.
  const expected = [6, 7, 7, 22, 20, 6];
  methods.forEach((step, i) => {
    let calls = 0;
    step((t, [x, v]) => {
      calls++;
      return [v, -x];
    }, 0, [1, 0], 1/128, [1, 1/128]);
    assert.equal(calls, expected[i]);
  });
});
