// The second chapter of the tutorial, on one neuron: what it says, what it works out, and its pictures.
import { NeuronLearner, digitForward } from '../../js/probability/index.js';
import { a as one, average, later, number, network } from './lessons.js';
import { cellOf, nice, walk } from './scene.js';

export const STEPS = 300; // of practice for one neuron
export const PAIRS = [[0, 1], [4, 9], [1, 7], [3, 8]];
export const SHOWN = 9; // the hidden neuron of the last part, counted from 0

export const PARTS = [
  {
    name: 'One long sum',
    tells: 'A neuron does very little. It has a number of its own for each of the 64 cells, called a weight. It multiplies the ink in each cell by the weight, and adds everything up. This one learned to look for a 0: a sum above nought means yes.',
  }, {
    name: 'Weights of your own',
    tells: 'Build a neuron that tells two digits apart. Paint a cell orange where ink should count for the first digit, and blue where it should count against it. Each scan lands in the picture below by its sum: get the first digit to the right of nought, and the second to the left.',
  }, {
    name: 'Where the sum begins',
    tells: 'A sum needn’t begin at nought. It begins at one more number, called the bias. A neuron with a low bias is hard to convince, and one with a high bias says yes easily. This neuron looks for an 8. Find the bias that suits it.',
  }, {
    name: 'Practice finds the weights',
    tells: 'Nobody paints weights by hand in a real network. Choose a digit, and watch a neuron that starts with nothing but zeros find 64 weights and a bias that tell this digit from the nine others.',
  }, {
    name: 'Nothing below nought',
    tells: 'Inside a network, most neurons don’t say yes or no. They pass their sum on to the next ones, but only if it is above nought. Otherwise they pass on 0. Without this bend, one layer after another would still come to nothing more than one long sum.',
  },
];

const ink = ({ cells }) => cells.map(a => a / 16);
export const sumOf = (weights, bias, { cells }) => cells.reduce((sum, a, k) => sum + weights[k] * a / 16, bias);
/** One neuron that has practised to find `digit`. The same scans always give the same one. */
export function finder(scans, digit, steps = STEPS) {
  const it = new NeuronLearner({ scans, yes: scan => scan.digit === digit });
  while (it.steps < steps) it.step();
  return it;
}
/** Weights of 1, 0 and −1 by the mean ink of the two digits: for the first where it has clearly more, against it where it has clearly less. */
export const painted = (first, second, least) => { const a = average(first), b = average(second); return a.map((v, k) => v - b[k] > least ? 1 : v - b[k] < -least ? -1 : 0); };
export const least = pair => pair[0] === 3 ? 2 : 4;
/** Of the scans that should be above nought and those that should be below it, how many are. */
export const split = (weights, bias, above, below) => [above.filter(it => sumOf(weights, bias, it) > 0).length, below.filter(it => sumOf(weights, bias, it) < 0).length];

export function neuron({ practice, still, colour, wake, draw, button, slider, words, brush }) {
  const { text, line, dot, cells, fill } = brush;
  const of = digit => practice.filter(it => it.digit === digit);
  const strongest = weights => Math.max(0.5, ...weights.map(Math.abs));
  let step = 0;

  // the first part
  const zero = later(() => finder(practice, 0));
  let scan = 10, cell = 27, n = 0, adding = false, added = false;
  // the second
  let pair = 0, mine = PAIRS.map(() => new Array(64).fill(0)), tool = 1, at = 27, helped = PAIRS.map(() => false);
  // the third
  const eight = later(() => finder(practice, 8));
  let bias = 0, pulled = false;
  // the fourth
  let digit = 0, learner = null, going = false, owed = 0;
  // the fifth
  const model = later(() => network(practice).model), each = later(() => { const its = model(); return practice.map(it => digitForward(its, ink(it)).layers[0]); });
  let shown = 4, moved = false;

  /** The sums of two kinds of scans: those that should be above nought stand on the line, and the others hang from it. */
  const heaps = (title, above, below, [nameAbove, nameBelow], { even = false } = {}) => ({
    title, min: 280, high: 210,
    draw(c, x, y, w, h) {
      const all = [...above, ...below], far = Math.max(2, ...all.map(Math.abs)) * 1.04, bins = Math.max(20, Math.round(w / 9)) | 1, wide = w / bins, mid = y + h / 2 - 4;
      const count = its => { const out = new Array(bins).fill(0); for (const s of its) out[Math.min(bins - 1, Math.floor((s + far) / (2 * far) * bins))]++; return out; };
      const [up, down] = [count(above), count(below)], room = h / 2 - 48, most = Math.max(1, ...up, ...down), X = s => x + (s + far) / (2 * far) * w;
      fill(c, colour().well, x, y, w, h - 22);
      for (const [its, dir, good, scale] of [[up, -1, 1, even ? Math.max(1, ...up) : most], [down, 1, -1, even ? Math.max(1, ...down) : most]]) its.forEach((many, i) => {
        if (!many) return;
        const middle = (i + 0.5) / bins * 2 - 1, high = Math.max(2, many / scale * room), fine = middle * good > 0;
        c.globalAlpha = fine ? 1 : 0.55;
        fill(c, good > 0 ? colour().for : colour().against, x + i * wide + 0.5, dir < 0 ? mid - high : mid, wide - 1, high);
        c.globalAlpha = 1;
      });
      line(c, [[x, mid], [x + w, mid]], { paint: colour().edge });
      line(c, [[X(0), y + 4], [X(0), y + h - 24]], { paint: colour().ink, wide: 1.5 });
      text(c, nameAbove, x + w - 8, y + 13, { align: 'right', paint: colour().text });
      text(c, nameBelow, x + 8, y + h - 36, { paint: colour().text });
      text(c, nice(-far, 0), x, y + h - 9);
      text(c, 'sum 0', X(0), y + h - 9, { align: 'center', paint: colour().text });
      text(c, nice(far, 0), x + w, y + h - 9, { align: 'right' });
    },
  });
  const grid = (title, its, options = {}) => ({ title, min: 130, max: 200, high: w => w, draw: (c, x, y, w) => cells(c, its, x, y, w, options), ...options.box });

  const products = () => practice[scan].cells.map((a, k) => a / 16 * zero().weights[k]);
  function boxes() {
    if (step === 0) {
      const all = products(), until = adding || n ? n : 0, sums = [zero().bias];
      for (const v of all) sums.push(sums.at(-1) + v);
      const box = { press: (x, y, w) => { cell = cellOf(x, y, w); draw(); } }, ring = adding ? Math.min(63, n) : cell;
      return [
        grid('The ink', practice[scan].cells, { ring, box }),
        grid('times its weights', zero().weights, { full: strongest(zero().weights), ring, box }),
        grid('is what each cell adds', all.map((v, k) => k < until ? v : 0), { full: 1.6, ring, box }),
        { title: 'The sum so far', min: 250, high: 200, draw(c, x, y, w, h) {
          const low = Math.min(-1, ...sums), high = Math.max(1, ...sums), X = i => x + 34 + i / 64 * (w - 42), Y = v => y + h - 24 - (v - low) / (high - low) * (h - 36);
          for (const v of [low, 0, high]) { line(c, [[X(0), Y(v)], [X(64), Y(v)]], { paint: v ? colour().line : colour().edge }); if (v === 0 || Math.abs(Y(v) - Y(0)) > 14) text(c, nice(v, 0), x + 28, Y(v), { align: 'right' }); }
          for (let i = 1; i <= until; i++) line(c, [[X(i - 1), Y(sums[i - 1])], [X(i), Y(sums[i])]], { paint: sums[i] < sums[i - 1] ? colour().against : sums[i] > sums[i - 1] ? colour().for : colour().soft, wide: 2.4 });
          dot(c, X(until), Y(sums[until]), 4.5, colour().ink);
          text(c, 'cell 1', X(0), y + h - 8);
          text(c, 'cell 64', X(64), y + h - 8, { align: 'right' });
        } },
      ];
    }
    if (step === 1) {
      const [a, b] = PAIRS[pair], A = of(a), B = of(b), its = mine[pair];
      const small = (title, scans) => ({ title, min: 90, max: 130, high: w => w, draw: (c, x, y, w) => cells(c, average(scans), x, y, w) });
      return [
        { title: 'Your weights', name: 'mine', min: 210, max: 250, high: w => w, drag: true, draw: (c, x, y, w) => cells(c, its, x, y, w, { full: 1.3, ring: at }),
          press(x, y, w, h, first) { const k = cellOf(x, y, w); if (!first && k === at && its[k] === tool) return; lay(k, first && its[k] === tool ? 0 : tool); } },
        small(`Every ${a} at once`, A), small(`Every ${b} at once`, B),
        heaps('Where each scan lands', A.map(it => sumOf(its, 0, it)), B.map(it => sumOf(its, 0, it)), [`each ${a} should be here`, `each ${b} should be here`]),
      ];
    }
    if (step === 2) {
      const others = practice.filter(it => it.digit !== 8);
      return [
        grid('What it looks for', eight().weights, { full: strongest(eight().weights) }),
        heaps('The sums of all 1,000 scans', of(8).map(it => sumOf(eight().weights, bias, it)), others.map(it => sumOf(eight().weights, bias, it)), ['each 8 should be here', 'all others should be here'], { even: true }),
      ];
    }
    if (step === 3) {
      const its = learner ?? new NeuronLearner({ scans: practice, yes: it => it.digit === digit }), others = practice.filter(it => it.digit !== digit);
      return [
        grid(`Its weights after ${its.steps} steps`, its.weights, { full: strongest(its.weights), box: { min: 180, max: 210 } }),
        heaps('The sums of all 1,000 scans', its.sums(of(digit)), its.sums(others), [`each ${digit} should be here`, 'all others should be here'], { even: true }),
      ];
    }
    const sums = each().map(it => it.preActivation[SHOWN]), sum = sums[shown];
    return [
      grid('The ink', practice[shown].cells),
      grid(`Hidden neuron ${SHOWN + 1}`, model()[0].weights[SHOWN], { full: strongest(model()[0].weights[SHOWN]) }),
      { title: 'What it passes on, against its sum', min: 270, high: 210, draw(c, x, y, w, h) {
        const low = Math.min(...sums) - 0.3, high = Math.max(...sums) + 0.3, X = v => x + 8 + (v - low) / (high - low) * (w - 16), Y = v => y + h - 44 - Math.max(0, v) / high * (h - 62);
        fill(c, colour().well, x, y, w, h);
        line(c, [[X(0), y + 6], [X(0), Y(0)]], { paint: colour().edge });
        c.globalAlpha = 0.35;
        for (const s of sums) line(c, [[X(s), Y(0) + 8], [X(s), Y(0) + 18]], { paint: colour().text });
        c.globalAlpha = 1;
        line(c, [[X(low), Y(0)], [X(0), Y(0)], [X(high), Y(high)]], { paint: colour().for, wide: 2.5 });
        line(c, [[X(sum), Y(0)], [X(sum), Y(sum)]], { paint: colour().accent, dash: [3, 3] });
        dot(c, X(sum), Y(sum), 6, colour().accent);
        text(c, 'sum 0', X(0), y + h - 11, { align: 'center', paint: colour().text });
        text(c, nice(low, 0), x + 6, y + h - 11);
        text(c, nice(high, 0), x + w - 6, y + h - 11, { align: 'right' });
      } },
    ];
  }

  function came() {
    if (step === 0) {
      const sum = sumOf(zero().weights, zero().bias, practice[scan]), one_ = practice[scan].digit;
      if (adding) return '';
      const part = `Row ${Math.floor(cell / 8) + 1}, column ${cell % 8 + 1}: ${practice[scan].cells[cell]}/16 ink × ${nice(zero().weights[cell])} = ${nice(products()[cell])}.`;
      return n ? `The sum is ${nice(sum)}, so it says ${sum > 0 ? 'yes' : 'no'}, and the scan is ${one(one_)}. ${part} Press any cell to see what it adds.` : `${part} Press any cell to see its part of the sum.`;
    }
    if (step === 1) {
      const [a, b] = PAIRS[pair], A = of(a), B = of(b), [x, y] = split(mine[pair], 0, A, B), all = A.length + B.length;
      if (!mine[pair].some(Boolean)) return 'With no weights, every sum is 0 and tells nothing.';
      return `It gets ${x} of the ${A.length} scans of ${one(a)} and ${y} of the ${B.length} scans of ${one(b)} on the right side, ${x + y} of ${all} together.${x + y === all ? ' Every one of them. That is a working neuron.' : helped[pair] ? ' These are the cells where one of the two digits clearly has more ink. Can you do better?' : x + y > 0.95 * all ? ' Hardly any are left.' : ''}`;
    }
    if (step === 2) {
      const A = of(8), B = practice.filter(it => it.digit !== 8), [x, y] = split(eight().weights, bias, A, B);
      return `With a bias of ${nice(bias)}, it finds ${x} of the ${A.length} scans of an 8, and rightly says no to ${y} of the ${B.length} others.${pulled ? ` Every step to the right wins some of the first and loses some of the second. Practice had settled on ${nice(eight().bias)}.` : ''}`;
    }
    if (step === 3) {
      if (!learner?.steps) return '';
      const B = practice.filter(it => it.digit !== digit), [x, y] = split(learner.weights, learner.bias, of(digit), B);
      return `It finds ${x} of the ${of(digit).length} scans of ${one(digit)}, and rightly says no to ${y} of the ${B.length} others.${learner.steps >= STEPS ? ' Orange is where ink speaks for this digit, and blue is where ink speaks against it. Blue matters as much: it is how the neuron rules the others out.' : ''}`;
    }
    const sum = each()[shown].preActivation[SHOWN], silent = each().filter(it => it.preActivation[SHOWN] <= 0).length;
    return `For this ${practice[shown].digit} its sum is ${nice(sum)}. ${sum > 0 ? 'That is above nought, so it passes it on as it is.' : 'That is below nought, so it passes on 0.'} The marks under the line are all 1,000 scans: for ${number(silent)} of them it stays silent. This is one of the 20 hidden neurons of the network from chapter 1.`;
  }

  function lay(k, value) {
    at = k;
    mine[pair] = mine[pair].map((w, i) => i === k ? value : w);
    helped[pair] = false;
    draw();
  }
  const pick = digits => { const all = practice.map((_, i) => i).filter(i => digits.includes(practice[i].digit)); return all[Math.floor(Math.random() * all.length)]; };
  const show = digits => { scan = pick(digits); n = 0; adding = false; draw(); };
  const controls = () => [
    () => [
      button(adding ? 'Skip to the end' : n ? 'Add them up again' : 'Add them up', () => { if (adding || still()) { n = 64; adding = false; } else { n = 0; adding = true; owed = 0; wake(); } added = true; draw(); }, { main: !added }),
      button('A scan of a 0', () => show([0])), button('Any other digit', () => show([1, 2, 3, 4, 5, 6, 7, 8, 9])),
    ],
    () => [
      ...PAIRS.map(([a, b], i) => button(`${a} or ${b}`, () => { pair = i; draw(); }, { on: i === pair })), words('Paint'),
      ...[[1, 'For'], [-1, 'Against'], [0, 'Nothing']].map(([value, name]) => button(name, () => { tool = value; draw(); }, { on: tool === value })),
      button('Show me one', () => { const [a, b] = PAIRS[pair]; mine[pair] = painted(of(a), of(b), least(PAIRS[pair])); helped[pair] = true; draw(); }),
      button('Clear', () => { mine[pair] = new Array(64).fill(0); helped[pair] = false; draw(); }),
    ],
    () => [slider('Bias', { min: -6, max: 6, step: 0.05, get: () => bias, set(v) { bias = v; pulled = true; draw(); }, show: nice })],
    () => [
      words('Look for'), ...Array.from({ length: 10 }, (_, d) => button(d, () => { digit = d; start(); }, { digit: true, on: learner ? d === digit : false })),
    ],
    () => [button('Another scan', () => { let next; do next = Math.floor(Math.random() * practice.length); while (each()[next].preActivation[SHOWN] > 0 === each()[shown].preActivation[SHOWN] > 0); shown = next; moved = true; draw(); }, { main: !moved })],
  ][step]();
  function start() {
    learner = new NeuronLearner({ scans: practice, yes: it => it.digit === digit });
    if (still()) while (learner.steps < STEPS) learner.step(); else { going = true; owed = 0; wake(); }
    draw();
  }

  return {
    boxes, came, controls,
    go(to) { step = to; },
    kind: () => [adding, n > 0, added, pair, tool, digit, learner !== null, moved].join(),
    done: () => [n === 64, split(mine[pair], 0, of(PAIRS[pair][0]), of(PAIRS[pair][1])).reduce((a, b) => a + b) > 180, pulled, learner?.steps >= STEPS, moved][step],
    seen: () => [
      `A scan of ${one(practice[scan].digit)}, the 64 weights, what each cell adds, and the sum growing cell by cell`,
      `Your weights, row by row: ${Array.from({ length: 8 }, (_, r) => mine[pair].slice(r * 8, r * 8 + 8).join(' ')).join('; ')}. Under them, where each scan lands by its sum`,
      'The weights of a neuron that looks for an 8, and where all scans land by their sums', `The weights of a neuron that looks for ${one(digit)}, and where all scans land by their sums`,
      `A scan of ${one(practice[shown].digit)}, the weights of the neuron, and a line that is flat below nought and rises above it`,
    ][step],
    keys: () => step === 0 ? 'The arrow keys go from cell to cell' : step === 1 ? 'The arrow keys go from cell to cell, and space paints' : '',
    key(key) {
      if (step > 1) return false;
      const to = walk(key, step ? at : cell, 8, 64);
      if (to !== null) { if (step) at = to; else cell = to; draw(); return true; }
      if (step === 1 && (key === ' ' || key === 'Enter')) { lay(at, mine[pair][at] === tool ? 0 : tool); return true; }
      return false;
    },
    tick(passed) {
      if (adding) { owed += passed * 22; while (owed >= 1 && n < 64) { n++; owed--; } if (n >= 64) adding = false; }
      if (going) { for (owed += passed * 60; owed >= 1 && learner.steps < STEPS; owed--) learner.step(); if (learner.steps >= STEPS) going = false; }
      return adding || going;
    },
    rest() { if (adding) { adding = false; n = 64; } going = false; },
  };
}
