// The fourth chapter of the tutorial, on one step of learning: what it says, what it works out, and its pictures.
import { DigitLearner, digitBatchGradient, digitForward } from '../../js/probability/index.js';
import { RATE, SEED, a as one, number, practised, right } from './lessons.js';
import { nice } from './scene.js';

export const EARLY = 30;  // steps of practice before this chapter begins
export const BATCH = 32;
export const WEIGHT = { layer: 1, row: 4, column: 11 }, ALONE = 5; // the one weight of the second part, and how long its steps are
export const RACE = 60; // steps of the fourth part

export const PARTS = [
  {
    name: 'How wrong is it?',
    tells: 'To get better, a network first has to know how wrong it is. Here is one after only 30 steps of practice. Look at the share that it gives to the right answer: the smaller that share, the higher its loss. All of it, 100%, would be a loss of 0.',
  }, {
    name: 'One weight, up or down?',
    tells: 'Take one of its 1,510 numbers and leave all others alone. Pull it, and watch the loss over 32 scans. The slope under the dot tells which way is down, and how steep it is. That is all a network needs in order to learn.',
  }, {
    name: 'All 1,510 at once',
    tells: 'The network works out the slope for every one of its numbers together. It begins at the answers: which shares are too high, and which too low? Then it goes backwards through the weights, to see which hidden neurons had a part in that, and from them to the cells. Take one step on this scan alone.',
  }, {
    name: 'Thirty-two at a time',
    tells: 'A step that suits one scan can spoil it for the others. So each step looks at 32 scans, and goes where the loss falls for them on average. Let two new networks race: one learns from a single scan at each step, the other from 32.',
  }, {
    name: 'How long a step?',
    tells: 'The slope says which way to go, but not how far. Here all 1,510 numbers move downhill together, for the same 32 scans. Too short a step gets almost nowhere, and too long a step lands on the other side, higher than before. Choose a length, and take a few steps.',
  },
];

const ink = ({ cells }) => cells.map(a => a / 16);
/** −ln of the share that the right answer gets, on average over `scans`. */
export const loss = (model, scans) => new DigitLearner({ scans, model }).check(scans).loss;
export const slopes = (model, scans) => digitBatchGradient(model, scans.map(ink), scans.map(it => it.digit)).gradients;
/** The model after a step of this length downhill, or null where a number gets out of hand. */
export function moved(model, by, rate) {
  const next = model.map(({ weights, bias }, i) => ({ weights: weights.map((row, j) => row.map((w, k) => w - rate * by[i].weights[j][k])), bias: bias.map((b, j) => b - rate * by[i].bias[j]) }));
  return next.every(({ weights, bias }) => [...weights.flat(), ...bias].every(v => Math.abs(v) <= 20)) ? next : null;
}
/** The model with another value for its one weight of the second part. */
export const withWeight = (model, value) => model.map(({ weights, bias }, i) => ({ bias, weights: i !== WEIGHT.layer ? weights : weights.map((row, j) => j !== WEIGHT.row ? row : row.map((w, k) => k === WEIGHT.column ? value : w)) }));

export function learning({ practice, still, colour, wake, draw, button, slider, brush }) {
  const { text, line, dot, cells, bars, fill } = brush, batch = practice.slice(0, BATCH), early = practised(practice, EARLY), model = early.model;
  const start = model[WEIGHT.layer].weights[WEIGHT.row][WEIGHT.column], digits = Array.from({ length: 10 }, (_, d) => d);
  const answers = early.answers(practice), missed = answers.map((it, i) => it === practice[i].digit ? -1 : i).filter(i => i >= 0);
  let step = 0;
  let scan = 7, looked = false;
  let weight = start, pulled = false;
  let single = 5, before = null, after = null, by = null;
  let race = null, racing = false, owed = 0;
  let length = 0.1, here = model, trail = [loss(model, batch)], lost = false;

  const shares = (title, its, right_, more = {}) => ({ title, min: 270, max: 430, high: 200, draw: (c, x, y, w, h) => bars(c, its, x, y, w, h, { low: 0, high: 1, names: digits.map(String), mark: right_, paint: i => i === right_ ? colour().accent : colour().soft, tell: v => (100 * v).toFixed(0), ...more }) });
  const picture = (title, i, size = 170) => ({ title, min: 110, max: size, high: w => w, draw: (c, x, y, w) => cells(c, practice[i].cells, x, y, w) });
  /** A curve of the loss, with dots on it. */
  const curve = (title, low, high, f, its, { foot, roof, base = 0, slope, steps = 90, ends = [low, high].map(v => nice(v, high - low > 3 ? 0 : 1)) } = {}) => ({
    title, min: 290, high: 250,
    draw(c, x, y, w, h) {
      const points = Array.from({ length: steps + 1 }, (_, i) => { const v = low + i / steps * (high - low); return [v, f(v)]; }), top = roof ?? Math.max(...points.map(p => p[1])) * 1.05;
      const X = v => x + 40 + (v - low) / (high - low) * (w - 50), Y = v => y + h - 40 - (Math.min(top, v) - base) / (top - base) * (h - 52), unit = top > 3 ? 1 : 0.5;
      fill(c, colour().well, x + 40, y + 6, w - 50, h - 46);
      for (let v = base; v <= top; v += unit) { line(c, [[X(low), Y(v)], [X(high), Y(v)]]); text(c, nice(v, 1), x + 32, Y(v), { align: 'right' }); }
      c.save(); c.beginPath(); c.rect(x + 40, y, w - 50, h - 38); c.clip();
      line(c, points.map(([v, s]) => [X(v), s > top ? y - 5 : Y(s)]), { paint: colour().text, wide: 2.4 });
      if (slope) { const [v, s, m] = slope, far = (high - low) * 0.13; line(c, [[X(v - far), Y(s - m * far)], [X(v + far), Y(s + m * far)]], { paint: colour().for, wide: 2.5 }); }
      for (const [v, s, main] of its) if (main) dot(c, X(v), Y(s), 7, colour().accent); else dot(c, X(v), Y(s), 4, colour().soft);
      c.restore();
      text(c, ends[0], X(low), y + h - 24);
      text(c, ends[1], X(high), y + h - 24, { align: 'right' });
      text(c, foot, X((low + high) / 2), y + h - 8, { align: 'center', paint: colour().text });
    },
  });

  let valley = null; // the curves take some hundred passes each, so they are kept while nothing under them changes
  const along = (key, make) => { if (valley?.key !== key) { const known = new Map(); valley = { key, f: v => { if (!known.has(v)) known.set(v, make(v)); return known.get(v); } }; } return valley.f; };
  let way = null;
  const slopesHere = () => { if (way?.of !== here) way = { of: here, by: slopes(here, batch) }; return way.by; };
  const reach = rate => { const it = moved(here, slopesHere(), rate); return it ? loss(it, batch) : 99; };
  const slopeOne = () => slopes(withWeight(model, weight), batch)[WEIGHT.layer].weights[WEIGHT.row][WEIGHT.column];

  function boxes() {
    if (step === 0) {
      const its = digitForward(model, ink(practice[scan])).probabilities, digit = practice[scan].digit, share = its[digit];
      return [
        picture('The scan', scan),
        shares(`Its shares in per cent. The answer is ${digit}`, its, digit),
        curve('The loss, by the share of the right answer', 0, 1, v => -Math.log(Math.max(v, 1e-4)), [[share, -Math.log(share), true]], { foot: 'share of the right answer', roof: 5, ends: ['0%', '100%'] }),
      ];
    }
    if (step === 1) {
      const f = along('one', v => loss(withWeight(model, v), batch)), m = slopeOne();
      return [
        curve('The loss over 32 scans, by this one weight', -3, 4, f, [[start, f(start), false], [weight, f(weight), true]], { foot: `weight from hidden neuron ${WEIGHT.column + 1} to the answer ${WEIGHT.row}`, slope: [weight, f(weight), m], base: 0.5 }),
      ];
    }
    if (step === 2) {
      if (!by) measure();
      const digit = practice[single].digit, target = digits.map(d => d === digit ? 1 : 0), now = after ?? before, change = by[0].weights.map(row => row.map(w => -w)), full = Math.max(...change.flat().map(Math.abs)) * 0.8;
      return [
        picture('The scan', single, 150),
        shares(after ? 'Its shares after the step' : 'Its shares, and where they should be', now.probabilities, digit, { goal: target }),
        { title: 'How each hidden neuron should change', min: 270, max: 430, high: 200, draw: (c, x, y, w, h) => { const its = by[0].bias.map(v => -v); bars(c, its, x, y, w, h, { names: its.map((_, j) => j % 2 ? '' : String(j + 1)), low: Math.min(-0.1, ...its), high: Math.max(0.1, ...its) }); } },
        { title: 'The step, for the 64 weights of each of the 20', min: 280, high: w => Math.ceil(20 / (w > 560 ? 10 : 5)) * (w / (w > 560 ? 10 : 5)), draw(c, x, y, w) { const wide = w > 560 ? 10 : 5, size = w / wide; change.forEach((its, j) => { const px = x + j % wide * size + 3, py = y + Math.floor(j / wide) * size + 3; cells(c, its, px, py, size - 8, { full }); fill(c, colour().paper, px, py, 21, 16); text(c, String(j + 1), px + 10, py + 8, { align: 'center', size: 13, paint: colour().text }); }); } },
      ];
    }
    if (step === 3) return [{
      title: 'The loss over all 1,000 scans, step by step', min: 290, high: 270,
      draw(c, x, y, w, h) {
        const top = 4, X = i => x + 40 + i / RACE * (w - 52), Y = v => y + h - 40 - Math.min(top, v) / top * (h - 76);
        for (let v = 0; v <= top; v++) { line(c, [[X(0), Y(v)], [X(RACE), Y(v)]]); text(c, String(v), x + 32, Y(v), { align: 'right' }); }
        for (let i = 0; i <= RACE; i += 20) text(c, String(i), X(i), y + h - 25, { align: 'center' });
        text(c, 'steps', X(RACE / 2), y + h - 8, { align: 'center', paint: colour().text });
        [['1 scan at a time', colour().soft, [5, 4], 'lone'], ['32 at a time', colour().accent, [], 'many']].forEach(([name, paint, dash, key], i) => {
          const px = x + 40 + i * 150;
          line(c, [[px, y + 14], [px + 24, y + 14]], { paint, dash, wide: 2.4 });
          text(c, name, px + 31, y + 14, { paint: colour().text });
          if (race) { c.save(); c.beginPath(); c.rect(x + 38, Y(top) - 1, w - 46, h); c.clip(); line(c, race[key].map((v, n) => [X(n), v > top ? Y(top) - 4 : Y(v)]), { paint, dash, wide: 2.4 }); c.restore(); }
        });
      },
    }];
    const f = along(here, reach);
    return [
      curve('The loss where a step of this length would land', 0, 4, f, [[0, f(0), false], [length, f(length), true]], { foot: 'length of the step', roof: Math.max(1, Math.min(4, f(4) * 1.05)), steps: 80 }),
      { title: 'The loss after each step that you took', min: 260, max: 420, high: 250, draw: (c, x, y, w, h) => { const its = trail.slice(-10), first = trail.length - its.length; bars(c, its, x, y, Math.min(w, its.length * 44 + 8), h, { low: 0, high: Math.max(1, ...its), names: its.map((_, i) => String(first + i)), paint: i => i === its.length - 1 ? colour().accent : colour().soft, tell: v => nice(v) }); } },
    ];
  }
  function measure() { by = slopes(model, [practice[single]]); before = digitForward(model, ink(practice[single])); after = null; }

  const told = share => share < 0.005 ? 'less than 1%' : share > 0.995 ? 'more than 99%' : `${(100 * share).toFixed(0)}%`;
  function came() {
    if (step === 0) {
      const its = digitForward(model, ink(practice[scan])), digit = practice[scan].digit, share = its.probabilities[digit];
      return `The right answer, ${digit}, gets ${told(share)} of the shares. That is a loss of ${nice(-Math.log(share))}.${its.prediction === digit ? share > 0.8 ? ' It is right and sure, so there is little to learn here.' : ' It is right, but not sure, so there is still something to learn.' : ` The network says ${its.prediction}. The more wrong it is, the more this scan has to teach it.`}`;
    }
    if (step === 1) {
      const f = along('one', v => loss(withWeight(model, v), batch)), m = slopeOne();
      return `At ${nice(weight)} the loss is ${nice(f(weight), 3)}, and the slope is ${nice(m, 3)}. ${Math.abs(m) < 0.004 ? 'It is nearly flat here: this weight alone can do no more.' : `So a ${m < 0 ? 'higher' : 'lower'} weight would be better, and a step goes ${m < 0 ? 'up' : 'down'} by the slope times a fixed length.`}${pulled ? '' : ' It starts at the grey dot.'}`;
    }
    if (step === 2) {
      const digit = practice[single].digit;
      if (!by) return '';
      if (!after) return `The ${digit} should get all of the shares and has ${told(before.probabilities[digit])}. Orange weights will go up, and blue ones down. Where a cell of the scan is empty nothing changes, because it had no part in the mistake.`;
      const next = new DigitLearner({ scans: practice, model: moved(model, by, RATE) });
      return `One step, and the ${digit} gets ${told(after.probabilities[digit])} of the shares instead of ${told(before.probabilities[digit])}. But look at all 1,000 scans: the network read ${number(right(early, practice))} of them before the step, and now it reads ${number(right(next, practice))}.${right(next, practice) < right(early, practice) ? ' It went too far for the sake of one.' : ''}`;
    }
    if (step === 3) {
      if (!race) return 'Both start from the same random numbers, and their steps have the same length.';
      const at = race.many.length - 1;
      if (racing) return '';
      return `After ${at} steps the loss is ${nice(race.many[at])} with 32 scans at a time and ${nice(race.lone[at])} with one. Always the same answer for all ten digits would give about 2.30. One scan at a time can work too, with much shorter steps. ${number(at * BATCH)} scans were looked at for the one line, and only ${at} for the other.`;
    }
    const f = along(here, reach), next = f(length), now = trail.at(-1);
    if (lost) return 'Its numbers grew out of hand, and it can’t go on from there. That happens with steps that are too long. Start over with a shorter one.';
    return `A step of ${nice(length)} would take the loss from ${nice(now)} to ${next > 90 ? 'nowhere' : nice(next)}. ${next > now ? 'That is worse than before: it jumps right across the valley.' : next > now - 0.03 ? 'That is hardly a change.' : 'That is a good step.'} The steps in this tutorial have a length of ${RATE}, and then the next 32 scans are looked at.`;
  }

  function race_() {
    const fresh = () => new DigitLearner({ scans: practice, seed: SEED });
    race = { a: fresh(), b: fresh(), lone: [], many: [] };
    note();
    owed = 0;
    if (still()) while (race.many.length <= RACE) forward(); else { racing = true; wake(); }
    draw();
  }
  const note = () => { race.lone.push(race.a.check(practice).loss); race.many.push(race.b.check(practice).loss); };
  const forward = () => { race.a.step(RATE, 1); race.b.step(RATE, BATCH); note(); };
  const controls = () => [
    () => [button('Another scan', () => { scan = Math.floor(Math.random() * practice.length); looked = true; draw(); }, { main: !looked }), button('One that it misreads', () => { let next; do next = missed[Math.floor(Math.random() * missed.length)]; while (next === scan); scan = next; looked = true; draw(); })],
    () => [
      slider('The weight', { min: -3, max: 4, step: 0.05, get: () => weight, set(v) { weight = v; pulled = true; draw(); }, show: nice }),
      button('A step downhill', () => { weight = Math.max(-3, Math.min(4, weight - ALONE * slopeOne())); pulled = true; draw(); }, { main: true }),
      button('Back to where it was', () => { weight = start; draw(); }),
    ],
    () => [after ? button('Undo the step', () => { after = null; draw(); }) : button('Take one step', () => { if (!by) measure(); after = digitForward(moved(model, by, RATE), ink(practice[single])); draw(); }, { main: true }),
      button('Another that it misreads', () => { let next; do next = missed[Math.floor(Math.random() * missed.length)]; while (next === single); single = next; measure(); draw(); })],
    () => [button(racing ? 'They’re on their way' : race ? 'Race again' : 'Start the race', () => { if (!racing) race_(); }, { main: !race })],
    () => [
      slider('Length of the step', { min: 0.01, max: 4, step: 0.01, get: () => length, set(v) { length = v; draw(); }, show: nice }),
      button('Take this step', () => { if (lost) return; const next = moved(here, slopesHere(), length); if (next) { here = next; trail.push(loss(here, batch)); } else lost = true; draw(); }, { main: true }),
      button('Start over', () => { here = model; trail = [loss(model, batch)]; lost = false; draw(); }),
    ],
  ][step]();

  return {
    boxes, came, controls,
    go(to) { step = to; },
    kind: () => [looked, after !== null, racing, race !== null].join(),
    done: () => [looked, pulled, after !== null, race !== null && !racing, trail.length > 2][step],
    seen: () => ['The scan, the ten shares, and the curve of the loss: it is 0 where the right answer gets everything, and rises without end as its share goes to nought', 'A curve of the loss against one weight, like a valley, with a dot where the weight is now', 'The scan, the ten shares, how the hidden neurons should change, and the change of their weights', 'Two lines of the loss, step by step', 'A curve of the loss against the length of the step, like a valley, and a bar for each step taken'][step],
    tick(passed) {
      if (racing) { for (owed += passed * 14; owed >= 1 && race.many.length <= RACE; owed--) forward(); if (race.many.length > RACE) racing = false; }
      return racing;
    },
    rest() { if (racing) { while (race.many.length <= RACE) forward(); racing = false; } },
  };
}
