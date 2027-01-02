import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { DigitLearner, NeuronLearner, digitForward, digitGradientStep, parseDigitModel, readScans, seeded } from '../../js/probability/index.js';

const read = name => readFileSync(new URL(`../../${name}`, import.meta.url), 'utf8');
const scans = readScans(read('data/digits/scans.txt'));
const flat = model => model.flatMap(({ weights, bias }) => [...weights.flat(), ...bias]);

test('a step of the fast learner is the step of the reference gradient', () => {
  const learner = new DigitLearner({ scans: scans.slice(0, 200), hidden: 7, seed: 5 });
  for (let n = 0; n < 12; n++) {
    const before = learner.model, used = learner.step(0.3).map(i => scans[i]);
    const { model } = digitGradientStep(before, used.map(({ cells }) => cells.map(a => a / 16)), used.map(({ digit }) => digit), 0.3);
    flat(model).forEach((value, i) => assert.ok(Math.abs(value - flat(learner.model)[i]) < 1e-13, `step ${n}, number ${i}`));
  }
});

test('each time round it takes every scan once, and the same seed gives the same run', () => {
  const [a, b, c] = [3, 3, 4].map(seed => new DigitLearner({ scans: scans.slice(0, 64), seed }));
  const used = [...a.step(0.1), ...a.step(0.1)];
  assert.deepEqual(used.slice().sort((x, y) => x - y), Array.from({ length: 64 }, (_, i) => i));
  assert.deepEqual([...b.step(0.1), ...b.step(0.1)], used);
  assert.deepEqual(a.model, b.model);
  assert.equal(a.rounds, 1);
  c.step(0.1);
  assert.notDeepEqual(c.model, a.model);
  const numbers = Array.from({ length: 10000 }, seeded(1));
  assert.ok(numbers.every(x => x >= 0 && x < 1) && Math.abs(numbers.reduce((x, y) => x + y) / 10000 - 0.5) < 0.02);
});

test('it learns to read, and with few scans it learns them by heart and reads others less well', () => {
  const after = (amount, hidden, steps) => { const it = new DigitLearner({ scans: scans.slice(0, amount), hidden, seed: 1 }); while (it.steps < steps) it.step(0.3); return [it.check(scans.slice(0, amount)), it.check(scans.slice(1000)), it]; };
  const [practice, unseen, learner] = after(1000, 20, 1000);
  assert.ok(practice.right > 0.98 && unseen.right > 0.9, `${practice.right}, ${unseen.right}`);
  const some = scans.slice(1000, 1100), right = some.filter(({ cells, digit }) => digitForward(learner.model, cells.map(a => a / 16)).prediction === digit).length;
  assert.equal(learner.check(some).right, right / 100); // it counts as digitForward does
  const [few, others] = after(50, 20, 500);
  assert.ok(few.right === 1 && others.right < 0.85, `${few.right}, ${others.right}`);
  assert.ok(after(1000, 5, 1000)[1].right < unseen.right - 0.1);
});

test('what makes no sense is refused', () => {
  const some = scans.slice(0, 3);
  for (const wrong of [{ hidden: 0 }, { hidden: 21 }, { hidden: 2.5 }, { seed: -1 }, { scans: [] }]) assert.throws(() => new DigitLearner({ scans: some, ...wrong }), RangeError);
  for (const [rate, batch] of [[0, 1], [2, 1], [NaN, 1], [0.1, 0], [0.1, 65]]) assert.throws(() => new DigitLearner({ scans: some }).step(rate, batch), RangeError);
  const blank = new Array(64).fill(0);
  for (const wrong of [{ cells: blank, digit: 12 }, { cells: [1, 2, 3], digit: 1 }, { cells: blank.with(5, 17), digit: 1 }, { cells: blank.with(5, 0.5), digit: 1 }, { digit: 1 }, null]) {
    assert.throws(() => new DigitLearner({ scans: [...some, wrong] }), RangeError);
    assert.throws(() => new NeuronLearner({ scans: [...some, wrong], yes: () => true }), RangeError);
  }
  assert.throws(() => new DigitLearner({ scans: some }).check([]), RangeError);
  for (const wrong of ['', '# only words', '0'.repeat(64), 'h'.repeat(64) + '1', '0'.repeat(65) + '1']) assert.throws(() => readScans(wrong), RangeError);
});

test('a step that would take a number out of hand isn’t taken', () => {
  const edge = { weights: Array.from({ length: 2 }, () => new Array(64).fill(20)), bias: [20, 20] }, out = { weights: Array.from({ length: 10 }, (_, i) => [i ? 0 : 20, 0]), bias: new Array(10).fill(0) };
  const learner = new DigitLearner({ scans: scans.filter(it => it.digit === 1).slice(0, 5), model: [edge, out] }), was = learner.model;
  assert.throws(() => learner.step(1), RangeError);
  assert.deepEqual(learner.model, was);
  assert.equal(learner.steps, 0);
});

test('holding several neurons at once is the same as cutting what they pass on', () => {
  const model = parseDigitModel(read('data/digits/mlp.tsv')), cut = structuredClone(model), off = [3, 9, 17];
  for (const row of cut[1].weights) for (const j of off) row[j] = 0;
  for (const { cells } of scans.slice(0, 20)) {
    const x = cells.map(a => a / 16);
    assert.deepEqual(digitForward(model, x, off.map(j => [j, 0])).logits, digitForward(cut, x).logits);
    assert.deepEqual(digitForward(model, x, [[3, 1.5]]).logits, digitForward(model, x, [3, 1.5]).logits);
  }
  const x = scans[0].cells.map(a => a / 16);
  assert.deepEqual(digitForward(model, x, []).logits, digitForward(model, x).logits);
  for (const wrong of [[[1, 0], [1, 2]], [[20, 0]], [[0, -1]], [[0]], 3]) assert.throws(() => digitForward(model, x, wrong), RangeError);
});
