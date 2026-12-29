import assert from 'node:assert/strict';
import test from 'node:test';
import { fourierCoefficients, fourierPoint, lissajous } from '@tonyxtyan/mathkit/analysis';

const near = (a, b) => assert.ok(Math.abs(a - b) < 1e-13, `${a} differs from ${b}`);
const norm2 = ({ x, y }) => x * x + y * y;

test('quadrature gives a circle and a common factor shortens the period', () => {
  for (const t of [0, 0.123, -0.25, 0.75]) {
    near(norm2(lissajous(t, 1, 1, Math.PI / 2)), 1);
    const a = lissajous(t, 4, 6), b = lissajous(t + 0.5, 4, 6);
    near(a.x, b.x);
    near(a.y, b.y);
  }
});

test('clockwise unit circle has just the negative fundamental', () => {
  const terms = fourierCoefficients([{x:1,y:0}, {x:0,y:-1}, {x:-1,y:0}, {x:0,y:1}]);
  assert.deepEqual(terms.map(t => t.k), [0, 1, 2, -1]);
  for (const term of terms) {
    near(term.x, term.k === -1 ? 1 : 0);
    near(term.y, 0);
  }
  const point = fourierPoint(terms.slice(-1), 1/8);
  near(point.x, Math.SQRT1_2);
  near(point.y, -Math.SQRT1_2);
});

test('odd and even transforms reconstruct samples and preserve mean square magnitude', () => {
  for (const n of [1, 7, 12]) {
    const samples = Array.from({ length: n }, (_, j) => ({ x: j / n, y: Math.cos(j) }));
    const terms = fourierCoefficients(samples);
    const power = list => list.reduce((sum, z) => sum + norm2(z), 0);
    near(power(terms), power(samples) / n);
    samples.forEach(({ x, y }, j) => {
      const point = fourierPoint(terms, j / n);
      near(point.x, x);
      near(point.y, y);
    });
  }
});

test('a 3 by 2 figure needs only four rotating vectors, even between samples', () => {
  const curve = t => lissajous(t, 3, 2, 0.4);
  const terms = fourierCoefficients(Array.from({ length: 16 }, (_, j) => curve(j / 16)));
  const dominant = terms.filter(term => norm2(term) > 1e-20);
  assert.deepEqual(dominant.map(t => t.k), [2, 3, -3, -2]);
  const p = fourierPoint(dominant, 0.37);
  near(p.x, curve(0.37).x);
  near(p.y, curve(0.37).y);
});

test('invalid samples, frequencies and times are refused', () => {
  for (const data of [[], Array(2), [{ x: NaN, y: 0 }]]) assert.throws(() => fourierCoefficients(data), RangeError);
  assert.throws(() => lissajous(0, 1.5, 2), RangeError);
  assert.throws(() => fourierPoint([], Infinity), RangeError);
  assert.throws(() => fourierPoint([{ k: 1, x: 0 }], 0), RangeError);
});
