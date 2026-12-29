import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  benchmarkSolver, convergenceOrder, stabilityResponse, symplecticDefect,
  rk4Step, backwardEulerStep, implicitMidpointStep, gaussLegendre4Step, radauIIA3Step,
} from '@tonyxtyan/mathkit/numerical-analysis';

const near = (x, y, tol = 1e-11) => assert.ok(Math.abs(x-y) < tol, `${x} differs from ${y}`);

test('real and complex amplification factors agree with the analytical functions', () => {
  near(stabilityResponse(rk4Step, -100).gain, 4004901, 1e-8);
  near(stabilityResponse(backwardEulerStep, -100).gain, 1/101);
  near(stabilityResponse(radauIIA3Step, -100).gain, 194/10406);
  near(stabilityResponse(gaussLegendre4Step, -100).gain, 9412/10612);
  const z = stabilityResponse(implicitMidpointStep, 0, 2);
  near(z.real, 0);
  near(z.imag, 1);
  near(z.gain, 1);
});

test('observed order, invariant drift, evaluation count and reversal measure different properties', () => {
  const run = (step, n) => benchmarkSolver(step, (_, [q,p]) => [p,-q], 0, [1,0], 1, n,
    [Math.cos(1),-Math.sin(1)], ([q,p]) => [q*q+p*p], true);
  const a = run(rk4Step, 10), b = run(rk4Step, 20), c = run(implicitMidpointStep, 10);
  assert.equal(a.evaluations, 40);
  assert.ok(a.seconds >= 0 && a.relativeError > 0);
  near(convergenceOrder(a.error, b.error), 4, 0.001);
  assert.ok(c.error > a.error && c.peakDrift[0] < 1e-11 && c.reverseError < 1e-11);
  assert.ok(a.peakDrift[0] > 1e-8 && a.reverseError > 1e-8);
  const zero = benchmarkSolver(rk4Step, () => [1], 1, [1], 0, 2, [0]);
  assert.equal(zero.relativeError, null);
  assert.equal(zero.reverseError, null);
});

test('canonical two-pair shear requires a symmetric derivative', () => {
  const a = [[1,0,2,3],[0,1,3,4],[0,0,1,0],[0,0,0,1]];
  near(symplecticDefect(a), 0);
  a[1][2] = 1;
  near(symplecticDefect(a), 2*Math.SQRT2);
  assert.throws(() => symplecticDefect([[1]]));
  assert.throws(() => convergenceOrder(0, 1));
  assert.throws(() => stabilityResponse(() => [NaN, 0], 0));
  assert.throws(() => benchmarkSolver(rk4Step, () => [0], 1, [0], 1, 1, [0]));
});
