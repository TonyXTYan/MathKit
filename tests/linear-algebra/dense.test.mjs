import assert from 'node:assert/strict';
import test from 'node:test';
import { solveLinear } from '@tonyxtyan/mathkit/linear-algebra';

test('independent row scales and a zero leading pivot', () => {
  const a = [[0, 2e-120], [1e120, 2e120]];
  const b = new Float64Array([4e-120, 7e120]);
  const [x, y] = solveLinear(a, b);
  assert.ok(Math.hypot(x - 3, y - 2) < 1e-14);
  assert.deepEqual(a, [[0, 2e-120], [1e120, 2e120]]);
  assert.deepEqual([...b], [4e-120, 7e120]);
  assert.deepEqual(solveLinear([[0, 1, 1], [2, 0, 1], [1, 0, 1]], [5, 5, 4]), [1, 2, 3]);
});

test('singular, ragged and non-finite inputs fail', () => {
  for (const a of [[[1, 2], [2, 4]], [[1, 1], [1, 1 + Number.EPSILON]],
    [[0, 0], [1, 2]], [[1], [1, 2]], [[1, 0], [Infinity, 1]]]) {
    assert.throws(() => solveLinear(a, [1, 2]), RangeError);
  }
  assert.throws(() => solveLinear([], []), RangeError);
  assert.throws(() => solveLinear([[1]], [NaN]), RangeError);
});
