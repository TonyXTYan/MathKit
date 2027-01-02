import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { INK, countDots, digitForward, parseDigitModel, plainDots, readScans, scanDots } from '../../js/probability/index.js';

const read = name => readFileSync(new URL(`../../${name}`, import.meta.url), 'utf8');
const scans = readScans(read('data/digits/scans.txt')), models = Object.fromEntries(['mlp', 'linear'].map(name => [name, parseDigitModel(read(`data/digits/${name}.tsv`))]));
const rows = read('tests/digit-ink.tsv').trim().split('\n').filter(line => !line.startsWith('#')).map(line => line.split('\t'));
const points = text => text.split('|').map(stroke => stroke.split(' ').map(p => p.split(',').map(Number)));
const says = (name, cells) => digitForward(models[name], cells.map(a => a / 16)).prediction;

test('a drawing becomes the same 64 numbers as in exact fractions', () => {
  assert.equal(rows.length, 27);
  for (const [name, strokes, prepared, plain] of rows) {
    assert.equal(countDots(scanDots(points(strokes))).join(), prepared, name);
    assert.equal(countDots(plainDots(points(strokes))).join(), plain, name);
  }
});

test('the scans are the test half of the set, number for number, and both networks read as many of them as was recorded', () => {
  const { inputHashes, models: recorded } = JSON.parse(read('data/digits/metadata.json'));
  const as = scans.map(({ cells, digit }) => `${[...cells, digit].join()}\n`).join('');
  assert.equal(createHash('sha256').update(as).digest('hex'), inputHashes.test); // the file optdigits.tes as the archive has it
  for (const name of ['mlp', 'linear']) assert.equal(scans.filter(({ cells, digit }) => says(name, cells) === digit).length, recorded[name].test.correct, name);
});

test('nine in ten of the scans have their ink between the two limits', () => {
  const ink = scans.map(({ cells }) => cells.reduce((a, b) => a + b, 0)), inside = ink.filter(a => a >= INK[0] && a <= INK[1]).length / ink.length;
  assert.ok(inside > 0.89 && inside < 0.92, String(inside));
});

/** Every made-up digit, larger and smaller, higher and lower, leaning and with a pen that wavers. */
function hands() {
  let seed = 7;
  const even = () => { seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0; return seed / 2 ** 32; }, bell = () => Math.sqrt(-2 * Math.log(1 - even())) * Math.cos(2 * Math.PI * even());
  const all = [];
  for (const [name, strokes] of rows.filter(([name]) => /^\d[a-d]$/.test(name))) for (let n = 0; n < 15; n++) {
    const [lean, turn, wide, high, wave, far] = [0.18 * bell(), 0.09 * bell(), 0.35 + 0.55 * even(), 0.4 + 0.5 * even(), 0.02 * bell(), 10 + 15 * even()];
    const [x0, y0] = [0.5 + (even() - 0.5) * (1 - wide), 0.5 + (even() - 0.5) * (1 - high)], [c, s] = [Math.cos(turn), Math.sin(turn)];
    all.push([Number(name[0]), points(strokes).map(stroke => stroke.map(([x, y]) => {
      const a = x + wave * Math.sin(far * y) - 0.5, b = y + wave * Math.cos(far * x) - 0.5, d = a - lean * b;
      return [x0 + wide * (c * d - s * b), y0 + high * (s * d + c * b)];
    }))]);
  }
  return all;
}
test('drawings are misread as they stand, and read once they are prepared like the scans', () => {
  const all = hands(), share = (name, dots) => all.filter(([digit, strokes]) => says(name, countDots(dots(strokes))) === digit).length / all.length;
  for (const name of ['mlp', 'linear']) {
    const [plain, prepared] = [share(name, plainDots), share(name, scanDots)];
    assert.ok(plain < 0.35 && prepared > 0.8, `${name}: ${plain} as they stand, ${prepared} prepared`);
  }
});

test('where a drawing stands and how large it is make no difference, and nothing stays nothing', () => {
  for (const [name, strokes, prepared] of rows) {
    if (name === 'dot') continue;
    const moved = points(strokes).map(stroke => stroke.map(([x, y]) => [0.25 + x / 2, 0.125 + y / 2]));
    assert.equal(countDots(scanDots(moved, 0.04)).join(), prepared, name); // halves and quarters, so nothing is rounded
  }
  assert.ok(scanDots([]).every(dot => dot === 0));
  for (const wrong of [null, [[]], [[[0, 1, 2]]], [[[0, NaN]]], [[[0, 1e9]]], [Array.from({ length: 5000 }, () => [0, 0])]]) assert.throws(() => scanDots(wrong), RangeError);
  assert.throws(() => scanDots([[[0, 0]]], 0), RangeError);
  assert.throws(() => countDots([1]), RangeError);
  assert.throws(() => countDots(new Array(1024).fill(0.5)), RangeError);
});
