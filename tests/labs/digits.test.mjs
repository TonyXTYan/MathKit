import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { countDots, digitForward, parseDigitModel, plainDots, readScans, scanDots, stableSoftmax } from '../../js/probability/index.js';
import { DIGITS, begun } from '../../labs/digits/hand.js';
import { length, passAt, phases, running, stops } from '../../labs/digits/pass.js';
import { AMOUNTS, LONG, PARTS, average, counts, percent, practised, right, wall, without } from '../../labs/digits/lessons.js';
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

// ---- the tutorial ----

const practice = scans.slice(0, 1000), test_ = scans.slice(1000);

test('the tutorial says what is so of the two sets', () => {
  assert.equal(test_.length, 797);
  assert.deepEqual(scans.slice(0, 10).map(it => it.digit), [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]); // ten scans are one of each digit
  const many = counts(practice);
  assert.equal(many.reduce((all, n) => all + n), 1000);
  assert.ok(Math.min(...many) >= 95 && Math.max(...many) <= 104, String(many)); // a fair mix, which also fits two rows of the wall
  const mean = average(practice.filter(it => it.digit === 1));
  assert.ok(mean.length === 64 && mean[3 * 8 + 4] > 12 && mean[3 * 8] < 2); // ones are dark in the middle and white at the side
  assert.equal(64 * 20 + 20 + 20 * 10 + 10, 1510);
  assert.ok(PARTS[3].tells.includes('1,510') && PARTS[4].tells.includes('797'));
});

test('practice lifts a network from guessing to nearly all of its own scans, and fewer of the new ones', () => {
  const before = practised(practice, 0), after = practised(practice, LONG);
  assert.ok(right(before, practice) < 150);
  assert.ok(right(after, practice) > 980);
  assert.ok(right(after, test_) / 797 > 0.9 && right(after, test_) / 797 < right(after, practice) / 1000);
});

test('the guide gives the numbers of the tutorial as they are', () => {
  const guide = read('docs/digit-network.md'), after = practised(practice, LONG), shares = AMOUNTS.map(n => percent(right(practised(practice.slice(0, n)), test_), 797));
  assert.ok(guide.includes(`${right(after, practice)} of 1000 and ${right(after, test_)} of 797`));
  assert.ok(guide.includes(`${shares.slice(0, 3).join(', ')} and ${shares[3]} of the test`), shares.join());
  assert.ok(guide.includes(`between ${Math.min(...counts(practice))} and ${Math.max(...counts(practice))} examples`));
});

test('with more examples the gap between known and new scans gets smaller', () => {
  const fresh = AMOUNTS.map(n => { const it = practised(practice.slice(0, n)); assert.equal(right(it, practice.slice(0, n)), n); return right(it, test_); });
  for (let i = 1; i < fresh.length; i++) assert.ok(fresh[i] > fresh[i - 1], String(fresh));
  assert.ok(fresh[0] / 797 > 0.5 && fresh[0] / 797 < 0.7 && fresh.at(-1) / 797 > 0.9);
});

test('a digit left out of practice is never read, and the others still are', () => {
  for (let digit = 0; digit < 10; digit++) {
    const it = without(digit, practice, test_);
    assert.equal(it.read[digit], 0);
    assert.equal(it.read.reduce((all, n) => all + n), it.all);
    assert.ok(it.most !== digit && it.others / it.rest > 0.9, `${digit}: ${it.others} of ${it.rest}`);
  }
});

test('every scan has a place of its own on the wall, in the row of its digit', () => {
  for (const width of [320, 460, 700, 1100]) {
    const ids = practice.map((_, i) => i), it = wall([{ title: 'One', ids, row: id => scans[id].digit }, { title: 'Two', ids: test_.map((_, i) => 1000 + i) }], width);
    assert.equal(it.place.size, 1797);
    assert.equal(new Set([...it.place.values()].map(([x, y]) => `${x.toFixed(2)} ${y.toFixed(2)}`)).size, 1797);
    for (const [x, y] of it.place.values()) assert.ok(x >= 26 && x + it.size <= width + 1e-6 && y >= 24 && y + it.size <= it.height + 1e-6);
    assert.equal(it.names.length, 10);
    const top = d => Math.min(...ids.filter(id => scans[id].digit === d).map(id => it.place.get(id)[1])), low = d => Math.max(...ids.filter(id => scans[id].digit === d).map(id => it.place.get(id)[1]));
    for (let d = 1; d < 10; d++) assert.ok(top(d) > low(d - 1));
  }
});

test('a share is 100% only of all, and 0% only of none', () => {
  assert.deepEqual([percent(999, 1000), percent(1000, 1000), percent(1, 1000), percent(0, 1000), percent(735, 797)], ['99%', '100%', '1%', '0%', '92%']);
});
