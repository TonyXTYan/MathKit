import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { countDots, digitForward, parseDigitModel, plainDots, readScans, scanDots, stableSoftmax } from '../../js/probability/index.js';
import { DIGITS, begun } from '../../labs/digits/hand.js';
import { length, passAt, phases, running, stops } from '../../labs/digits/pass.js';
import { SURE, TRIES } from '../../labs/digits/tries.js';

const read = name => readFileSync(new URL(`../../${name}`, import.meta.url), 'utf8');
const scans = readScans(read('data/digits/scans.txt')), models = Object.fromEntries(['mlp', 'linear'].map(name => [name, parseDigitModel(read(`data/digits/${name}.tsv`))]));
const near = (a, b) => { assert.equal(a.length, b.length); a.forEach((value, i) => assert.ok(Math.abs(value - b[i]) < 1e-12, `${value} and ${b[i]}`)); };

test('a digit arrives at the very numbers of the network, by sums that are true on the way', () => {
  for (const name of ['mlp', 'linear']) for (const held of name === 'mlp' ? [null, [[9, 0], [2, 0]]] : [null]) {
    const model = models[name], x = scans[5].cells.map(a => a / 16), forward = digitForward(model, x, held), layers = model.length, last = model.at(-1), into = forward.layers.at(-1).input;
    for (const t of [length(layers), 1e9, Infinity]) {
      const end = passAt(model, forward, t);
      assert.ok(end.done && end.part === 1);
      assert.deepEqual([end.scores, end.shares], [forward.logits, forward.probabilities]);
      if (layers === 2) assert.deepEqual(end.hidden.map(it => it.out), forward.layers[0].usedActivation);
    }
    const seen = new Set();
    for (let i = 0; i < 300; i++) {
      const t = i / 300 * length(layers), at = passAt(model, forward, t);
      seen.add(at.phase);
      assert.equal(at.done, false);
      const sum = ({ weights, bias }, input, n) => weights.map((row, i) => row.slice(0, n).reduce((all, w, k) => all + w * input[k], bias[i]));
      if (at.phase === 'weigh') near(layers === 2 ? at.hidden.map(it => it.sum) : at.scores, sum(model[0], x, at.n));
      if (at.phase === 'add') near(at.scores, sum(last, into, at.n));
      if (at.phase === 'share') near(at.shares, stableSoftmax(forward.logits.map(a => a * at.part)).probabilities); else assert.equal(at.shares, null);
    }
    assert.deepEqual([...seen], phases(layers).map(([phase]) => phase));
    assert.equal(stops(layers).at(-1), length(layers));
    const start = passAt(model, forward, 0);
    assert.deepEqual(layers === 2 ? start.hidden.map(it => it.sum) : start.scores, model[0].bias);
  }
});

test('the sum of a neuron begins at its bias and ends at its score', () => {
  const model = models.mlp, forward = digitForward(model, scans[7].cells.map(a => a / 16));
  model.forEach(({ weights, bias }, layer) => weights.forEach((row, i) => {
    const { input, preActivation } = forward.layers[layer], all = running({ weights: row, bias: bias[i], input, preActivation: preActivation[i] });
    assert.deepEqual([all[0], all.at(-1), all.length], [bias[i], preActivation[i], row.length + 1]);
    near([all.at(-2) + row.at(-1) * input.at(-1)], [preActivation[i]]);
  }));
});

test('what the lab says of its examples is so', () => {
  const said = it => {
    const cells = it.scan === undefined ? countDots((it.fit === false ? plainDots : scanDots)(it.strokes)) : scans[it.scan].cells;
    return digitForward(models[it.net ?? 'mlp'], cells.map(a => a / 16));
  };
  for (const it of TRIES) assert.equal(said(it).prediction, it.reads, it.name);
  const by = name => TRIES.find(it => it.name === name), top = name => Math.max(...said(by(name)).probabilities);
  assert.ok(top('A heart') > 0.95); // no digit at all, and it is sure
  assert.equal(scans[by('A scan it reads').scan].digit, by('A scan it reads').reads);
  assert.notEqual(scans[by('A scan that fools it').scan].digit, by('A scan that fools it').reads);
  assert.ok(top('A scan that fools it') > 0.99);
  assert.ok(top('A scan in doubt') < 0.5);
  assert.equal(said({ ...by('Small, in a corner'), fit: true }).prediction, 3);
});

test('how often the networks were right when they were sure is as it was recorded', () => {
  const { models: recorded } = JSON.parse(read('data/digits/metadata.json'));
  for (const name of ['mlp', 'linear']) {
    assert.deepEqual(SURE[name], recorded[name].test.reliability.map(({ correct, count }) => [correct, count]));
    assert.equal(SURE[name].reduce((all, [, count]) => all + count, 0), scans.length);
  }
});

test('the digits that write themselves are read right from their last stroke, and a pen goes along them from end to end', () => {
  const script = [...read('labs/digits/lab.js').match(/const SCRIPT = (\[\[.*\]\]);/)[1].matchAll(/\[(\d), (\d)\]/g)].map(it => [Number(it[1]), Number(it[2])]);
  assert.equal(script.length, 9);
  for (const [digit, way] of script) {
    const strokes = DIGITS[digit][way];
    assert.equal(digitForward(models.mlp, countDots(scanDots(strokes)).map(a => a / 16)).prediction, digit);
    assert.deepEqual(begun(strokes, 1).map(stroke => stroke.length), strokes.map(stroke => stroke.length));
    begun(strokes, 1).flat().forEach((p, i) => near(p, strokes.flat()[i]));
    assert.ok(begun(strokes, 0.3).flat().length < strokes.flat().length);
  }
});

test('the strip of 64 numbers takes the height of its row and never makes it', () => {
  const rules = [...read('labs/digits/lab.html').matchAll(/\.net > #strip \{([^}]*)\}/g)].map(it => it[1]);
  assert.equal(rules.length, 2);
  assert.match(rules[0], /(^|[ ;])height: 0;/); // with 100% the page grew without end wherever a pixel isn't a whole number of dots
  assert.match(rules[0], /min-height: 100%;/);
  assert.match(rules[1], /(^|[ ;])height: 10px; min-height: 0;/);
});
