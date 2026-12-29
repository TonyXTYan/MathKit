import assert from 'node:assert/strict';
import test from 'node:test';
import { crossProductMatrix, rotationMatrix } from '../../js/linear-algebra/index.js';

const multiply = (A, B) => A.map((row) => B[0].map((_, j) => row.reduce((sum, x, k) => sum + x * B[k][j], 0)));
const transpose = (A) => A[0].map((_, j) => A.map((row) => row[j]));
const identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
const near = (A, B, tolerance) => A.forEach((row, i) => row.forEach((x, j) =>
  assert.ok(Math.abs(x - B[i][j]) <= tolerance, `entry ${i},${j}: ${x} is not ${B[i][j]}`)));

// A second route to the same matrix: the exponential series Σ Kⁿ/n!, summed term by term.
function exponential(K) {
  let term = identity;
  let sum = identity;
  for (let n = 1; n <= 40; n++) {
    term = multiply(term, K).map((row) => row.map((x) => x / n));
    sum = sum.map((row, i) => row.map((x, j) => x + term[i][j]));
  }
  return sum;
}

const vectors = [[0, 0, 0], [1e-9, 0, 2e-9], [0.3, -0.2, 0.5], [1, 2, -2], [Math.PI, 0, 0]];

test('the matrix acts as the cross product', () => {
  near(multiply(crossProductMatrix([1, 2, 3]), [[4], [5], [6]]), [[-3], [6], [-3]], 0);
});

test('a quarter turn about z takes x to y', () => {
  near(multiply(rotationMatrix([0, 0, Math.PI / 2]), [[1], [0], [0]]), [[0], [1], [0]], 1e-15);
});

test('the closed form agrees with the exponential series', () => {
  for (const w of vectors) near(rotationMatrix(w), exponential(crossProductMatrix(w)), 1e-13);
});

test('a rotation is orthogonal and keeps its axis, for tiny and huge angles too', () => {
  const tiny = Number.MIN_VALUE;
  for (const w of [...vectors, [tiny, 0, 0], [0, tiny, tiny], [1e200, 0, 0], [1e150, -2e150, 1e149]]) {
    const R = rotationMatrix(w);
    near(multiply(transpose(R), R), identity, 1e-14);
    const largest = Math.max(...w.map(Math.abs)) || 1;
    const axis = w.map((x) => [x / largest]);
    near(multiply(R, axis), axis, 1e-14);
  }
});

test('unusable input is refused', () => {
  assert.throws(() => rotationMatrix([1, 2]), RangeError);
  assert.throws(() => rotationMatrix([0, NaN, 0]), RangeError);
  assert.throws(() => crossProductMatrix([1, , 3]), RangeError);
  assert.throws(() => rotationMatrix([Number.MAX_VALUE, Number.MAX_VALUE, 0]), RangeError);
});
