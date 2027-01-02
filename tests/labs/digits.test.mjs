import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { DigitLearner, NeuronLearner, countDots, digitForward, parseDigitModel, plainDots, readScans, scanDots, stableSoftmax } from '../../js/probability/index.js';
import { DIGITS, begun } from '../../labs/digits/hand.js';
import { length, passAt, phases, running, stops } from '../../labs/digits/pass.js';
import { AMOUNTS, LONG, PARTS, average, counts, network, percent, practised, right, wall, without } from '../../labs/digits/lessons.js';
import * as alone from '../../labs/digits/neuron.js';
import * as middle from '../../labs/digits/between.js';
import * as step from '../../labs/digits/learning.js';
import { brushes, flow, nice } from '../../labs/digits/scene.js';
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

// ---- the chapters on one neuron, the hidden layer and a step ----

const of = digit => practice.filter(it => it.digit === digit), ink = ({ cells }) => cells.map(a => a / 16);

test('one neuron learns downhill, from nothing but zeros', () => {
  const scans = practice.slice(0, 50), yes = it => it.digit === 3, it = new NeuronLearner({ scans, yes });
  const loss = (weights, bias) => scans.reduce((all, scan) => all + Math.log1p(Math.exp((yes(scan) ? -1 : 1) * alone.sumOf(weights, bias, scan))), 0) / scans.length;
  assert.ok(it.bias === 0 && it.weights.every(w => w === 0));
  it.step(0.5);
  const { weights, bias } = it, h = 1e-5;
  it.step(0.5);
  for (const k of [3, 20, 36, 59]) assert.ok(Math.abs((loss(weights.with(k, weights[k] + h), bias) - loss(weights.with(k, weights[k] - h), bias)) / (2 * h) - (weights[k] - it.weights[k]) / 0.5) < 1e-8);
  assert.ok(Math.abs((loss(weights, bias + h) - loss(weights, bias - h)) / (2 * h) - (bias - it.bias) / 0.5) < 1e-8);
  assert.throws(() => it.step(0), RangeError);
});

test('a learner can go on from a network, and without some neurons it is that network with them held at 0', () => {
  const { model } = network(practice), its = new DigitLearner({ scans: practice, model });
  assert.deepEqual(its.model, model);
  assert.deepEqual(its.answers(test_), network(practice).answers(test_));
  assert.throws(() => new DigitLearner({ scans: practice, model: models.linear }), RangeError);
  for (const off of [[8], [0, 11, 19]]) assert.deepEqual(middle.without(model, new Set(off)).answers(test_.slice(0, 60)), test_.slice(0, 60).map(it => digitForward(model, ink(it), off.map(j => [j, 0])).prediction));
});

test('what the chapter on one neuron says is so', () => {
  const guide = read('docs/digit-network.md');
  for (const pair of alone.PAIRS) { // the weights that the lab offers do well, and leave something to do
    const [A, B] = pair.map(of), [x, y] = alone.split(alone.painted(A, B, alone.least(pair)), 0, A, B);
    assert.ok(x + y < A.length + B.length && x + y > 0.96 * (A.length + B.length), `${pair}: ${x + y}`);
  }
  for (let digit = 0; digit < 10; digit++) {
    const it = alone.finder(practice, digit), [x, y] = alone.split(it.weights, it.bias, of(digit), practice.filter(scan => scan.digit !== digit));
    assert.ok(x + y > 960 && x > 0.65 * of(digit).length, `${digit}: ${x} and ${y}`);
  }
  const eight = alone.finder(practice, 8), others = practice.filter(it => it.digit !== 8);
  assert.equal(nice(eight.bias), '−1.76');
  assert.ok(alone.split(eight.weights, 0, of(8), others).reduce((a, b) => a + b) < alone.split(eight.weights, eight.bias, of(8), others).reduce((a, b) => a + b)); // the bias is worth finding
  assert.ok(guide.includes(`finds ${alone.split(eight.weights, 0, of(8), others)[0]} of the 98`) && guide.includes(`wrongly says yes to ${others.length - alone.split(eight.weights, 0, of(8), others)[1]} others`));
});

test('no single neuron solves the puzzle of two cells, and two in between do', () => {
  let most = 0;
  for (let a = -20; a <= 20; a++) for (let b = -20; b <= 20; b++) for (let c = -20; c <= 20; c++) {
    const sums = middle.CASES.map(it => a * it.a + b * it.b + c);
    assert.equal(sums[1] + sums[2], sums[0] + sums[3]);
    most = Math.max(most, middle.CASES.filter((it, i) => sums[i] > 0 === it.yes).length);
  }
  assert.equal(most, 3);
  const good = second => middle.CASES.filter(it => middle.pair(it, second).sum > 0 === it.yes).length;
  assert.deepEqual([good(true), good(false)], [4, 3]);
  const area = its => Math.abs(its.reduce((all, [x, y], i) => { const [u, v] = its[(i + 1) % its.length]; return all + x * v - u * y; }, 0)) / 2;
  assert.equal(area(middle.side((a, b) => a + b - 1, 0, 1)), 0.5);
  assert.deepEqual([middle.side(() => -1, 0, 1).length, area(middle.side(() => 1, 0, 2))], [0, 4]);
});

test('for odd or even a hidden layer helps clearly, and for the ten digits only a little', () => {
  const one = middle.oddOrEven('one', practice, test_), twenty = middle.oddOrEven('twenty', practice, test_), guide = read('docs/digit-network.md');
  assert.ok(twenty.fresh - one.fresh > 30 && twenty.known - one.known > 30, `${one.fresh} and ${twenty.fresh}`);
  assert.ok(guide.includes(`${percent(one.fresh, 797)} of the test alone, and ${percent(twenty.fresh, 797)} with 20`));
  const all = name => SURE[name].reduce((sum, [good]) => sum + good, 0);
  assert.deepEqual([all('mlp'), all('linear')], [1717, 1707]);
});

test('one neuron can matter much and another not at all', () => {
  const { model } = network(practice), left = Array.from({ length: 20 }, (_, j) => right(middle.without(model, new Set([j])), test_)), guide = read('docs/digit-network.md');
  assert.equal(right(network(practice), test_), 735);
  assert.ok(Math.min(...left) === left[8] && left[8] < 650 && left[10] === 735);
  assert.ok(guide.includes(`Without neuron 9 it reads ${left[8]} of them`));
});

test('a step goes down the slope that the lab draws, and what the lab says of its length is so', () => {
  const model = practised(practice, step.EARLY).model, batch = practice.slice(0, step.BATCH), h = 1e-4, { layer, row, column } = step.WEIGHT, at = model[layer].weights[row][column];
  const by = step.slopes(model, batch), change = (step.loss(step.withWeight(model, at + h), batch) - step.loss(step.withWeight(model, at - h), batch)) / (2 * h);
  assert.ok(Math.abs(change - by[layer].weights[row][column]) < 1e-6);
  const after = rate => step.loss(step.moved(model, by, rate), batch), now = step.loss(model, batch);
  assert.ok(now - after(0.1) < 0.05 && now - after(1) > 0.1 && after(3) > now); // too short, good, too long
  assert.equal(step.moved(model, by, 1e6), null);
  const lone = practice[5], one = step.moved(model, step.slopes(model, [lone]), 0.3), share = its => digitForward(its, ink(lone)).probabilities[lone.digit], good = its => right(new DigitLearner({ scans: practice, model: its }), practice);
  assert.ok(share(model) < 0.1 && share(one) > 0.99 && good(model) > 800 && good(one) < 200, `${good(model)} and ${good(one)}`); // what suits one scan spoils the others
  assert.ok(read('docs/digit-network.md').includes(`from ${good(model)} of 1000 to ${good(one)}`));
});

test('32 scans at a time learn where one at a time doesn’t, with steps of this length', () => {
  const race = batch => { const it = new DigitLearner({ scans: practice, seed: 1 }); while (it.steps < step.RACE) it.step(0.3, batch); return it.check(practice).loss; };
  assert.ok(race(32) < 0.5 && race(1) > 2);
  const short = new DigitLearner({ scans: practice, seed: 1 });
  while (short.steps < 2000) short.step(0.03, 1);
  assert.ok(short.check(practice).loss < 0.2); // with much shorter steps one at a time works too
});

test('every part of these chapters draws and speaks, at every width, after each of its buttons', () => {
  const said = [], c = new Proxy({}, { get: (it, key) => it[key] ?? ((...at) => { if (at.some(v => typeof v === 'number' && !Number.isFinite(v))) throw new Error(`${String(key)}(${at})`); if (key === 'fillText') said.push(at[0]); }), set: (it, key, value) => { it[key] = value; return true; } });
  const colour = () => new Proxy({}, { get: () => '#000' }), brush = brushes({ grey: () => [0, 0, 0], signed: () => [0, 0, 0], colour });
  const tools = { scans, practice, test: test_, colour, brush, still: () => true, wake() {}, draw() {}, button: (text, press) => ({ text, press }), slider: (name, its) => its, words: text => ({ text }) };
  for (const [{ PARTS: parts }, make] of [[alone, alone.neuron], [middle, middle.between], [step, step.learning]]) {
    const page = make(tools);
    const look = () => {
      for (const width of [300, 460, 960]) {
        const { places, height } = flow(page.boxes(), width);
        for (const { box, x, y, w, h } of places) { assert.ok(x >= 0 && x + w <= width + 0.01 && y + h <= height, `${box.title} at ${width}`); box.draw(c, x, y, w, h); said.push(box.title); }
      }
      said.push(page.came(), page.seen(), page.kind());
      page.done();
    };
    parts.forEach((_, i) => {
      page.go(i);
      look();
      for (const it of page.controls()) {
        if (it.press) { it.press(); look(); }
        if (it.set) for (const value of [it.min, it.max, (it.min + it.max) / 2]) { it.set(value); it.show(it.get()); look(); }
      }
      for (const key of ['ArrowRight', 'ArrowDown', ' ', 'a']) { page.key?.(key); look(); }
    });
  }
  for (const text of said) assert.ok(!/undefined|NaN|Infinity|null|—| a 8|\b8 of an/.test(text), text);
});
