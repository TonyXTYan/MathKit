// The third chapter of the tutorial, on the hidden layer: what it says, what it works out, and its pictures.
import { DigitLearner, NeuronLearner, digitForward } from '../../js/probability/index.js';
import { SAME, a as one, later, number, network, percent, practised, right } from './lessons.js';
import { nice, signedNice, walk } from './scene.js';

export const PARTS = [
  {
    name: 'A puzzle for one neuron',
    tells: 'Here are just two cells, each empty or full. The neuron should say yes when exactly one of them is full. Pull its two weights and its bias. Can you get all four cases right?',
  }, {
    name: 'Two neurons in between',
    tells: 'Now two neurons stand between the cells and the answer. Both add up the two cells, but the second starts from −1, so it only speaks up when both are full. The answer takes the first, less twice the second, with a bias of −0.5.',
  }, {
    name: 'Odd or even?',
    tells: 'The same happens with real scans. Is the digit odd or even? An odd one may be a 1, a 3 or a 7, and those don’t share one shape. Let one neuron practise on that question, and then a network with 20 neurons in between.',
  }, {
    name: 'What each one picks up',
    tells: 'These are the 20 hidden neurons of the network from chapter 1. Nobody told them what to look for, and their maps still have some of the random start in them. Press one to see which digits make it speak up, and the scans that it answers to most strongly.',
  }, {
    name: 'The answers add up votes',
    tells: 'Each of the ten answers is a neuron too. Its 64 cells are now the 20 hidden neurons: it gives each of them a weight, and adds up what they pass on. So every hidden neuron votes for some answers and against others. Choose an answer to see its votes.',
  }, {
    name: 'Switch some off',
    tells: 'How much does the network need each of its neurons? Press one to switch it off, so that it passes on 0. The network takes the test again at once.',
  },
];

/** The four cases of two cells, and whether exactly one is full. */
export const CASES = [[0, 0], [1, 0], [0, 1], [1, 1]].map(([a, b]) => ({ a, b, yes: a !== b }));
/** The second part's network: what its two neurons pass on, and the sum of its answer. `second` is off when it is taken away. */
export function pair({ a, b }, second = true) {
  const first = Math.max(0, a + b), other = second ? Math.max(0, a + b - 1) : 0;
  return { first, other, sum: first - 2 * other - 0.5 };
}
/** The part of a square where `sum`, which changes evenly over it, is above nought: its corners, in order. */
export function side(sum, low, high) {
  const corners = [[low, low], [high, low], [high, high], [low, high]], out = [];
  corners.forEach((p, i) => {
    const q = corners[(i + 1) % 4], a = sum(...p), b = sum(...q);
    if (a > 0) out.push(p);
    if (a > 0 !== b > 0) { const s = a / (a - b); out.push([p[0] + (q[0] - p[0]) * s, p[1] + (q[1] - p[1]) * s]); }
  });
  return out;
}
const parity = scans => scans.map(({ cells, digit }) => ({ cells, digit: digit % 2 }));
/** Odd or even: what one neuron makes of it, or a network with 20 in between, after the same number of steps. `said` has true for odd. */
export function oddOrEven(kind, practice, test) {
  let ask;
  if (kind === 'one') { const it = new NeuronLearner({ scans: practice, yes: scan => scan.digit % 2 === 1 }); while (it.steps < SAME) it.step(); ask = scans => it.sums(scans).map(sum => sum > 0); }
  else { const it = practised(parity(practice)); ask = scans => it.answers(scans).map(digit => digit === 1); } // the other eight answers never come up in practice
  const said = ask(test), good = (scans, all) => all.filter((it, i) => it === (scans[i].digit % 2 === 1)).length;
  return { said, fresh: good(test, said), known: good(practice, ask(practice)) };
}
/** The network without some of its hidden neurons: nothing that they pass on counts. */
export const without = (model, off) => new DigitLearner({ scans: [{ cells: new Array(64).fill(0), digit: 0 }], model: model.map(({ weights, bias }, layer) => ({ bias, weights: layer ? weights.map(row => row.map((w, j) => off.has(j) ? 0 : w)) : weights })) });

export function between({ practice, test, colour, draw, button, slider, words, brush }) {
  const { text, line, dot, cells, bars, fill } = brush, model = later(() => network(practice).model);
  const passed = later(() => { const its = model(); return practice.map(({ cells }) => digitForward(its, cells.map(a => a / 16))); });
  const means = later(() => Array.from({ length: 20 }, (_, j) => Array.from({ length: 10 }, (_, d) => { const its = passed().filter((_, i) => practice[i].digit === d); return its.reduce((all, it) => all + it.layers[0].usedActivation[j], 0) / its.length; })));
  let step = 0;
  let own = { left: 0, right: 0, bias: 0 }, pulled = false, second = true, parted = false;
  const tries = new Map();
  let asked = null;
  let chosen = 9, looked = false;
  let shown = 24, answer = practice[24].digit, voted = false;
  let off = new Set(), at = 8, cut = false;

  const own_ = ({ a, b }) => Math.round((own.left * a + own.right * b + own.bias) * 1000) / 1000;
  const solved = () => CASES.filter(it => own_(it) > 0 === it.yes).length;
  const two = (c, x, y, size, { a, b }) => [a, b].forEach((full, i) => { fill(c, full ? colour().ink : colour().well, x + i * (size + 3), y, size, size); c.strokeStyle = colour().edge; c.lineWidth = 1; c.strokeRect(x + i * (size + 3) + 0.5, y + 0.5, size - 1, size - 1); });
  const mark = (c, x, y, good) => good ? line(c, [[x - 6, y], [x - 1, y + 5], [x + 7, y - 6]], { paint: colour().text, wide: 2.2 }) : (line(c, [[x - 5, y - 5], [x + 5, y + 5]], { paint: colour().for, wide: 2.2 }), line(c, [[x + 5, y - 5], [x - 5, y + 5]], { paint: colour().for, wide: 2.2 }));

  /** A plane of two numbers, shaded where the sum says yes, with the four cases on it. */
  const plane = (title, sum, where, [low, high], [across, up]) => ({
    title, min: 230, max: 280, high: w => w,
    draw(c, x, y, w) {
      const left = x + 28, size = w - 34, top = y + 4, X = v => left + (v - low) / (high - low) * size, Y = v => top + size - (v - low) / (high - low) * size;
      fill(c, colour().well, left, top, size, size);
      const edge = side(sum, low, high);
      if (edge.length) {
        Object.assign(c, { globalAlpha: 0.3, fillStyle: colour().for });
        c.beginPath();
        edge.forEach(([a, b], i) => c[i ? 'lineTo' : 'moveTo'](X(a), Y(b)));
        c.fill();
        c.globalAlpha = 1;
      }
      for (const it of CASES) {
        const [px, py] = [X(where(it)[0]), Y(where(it)[1])];
        dot(c, px, py, 9, colour().ink);
        if (!it.yes) dot(c, px, py, 6.5, colour().paper);
      }
      text(c, across, left + size / 2, y + w - 10, { align: 'center' });
      c.save(); c.translate(x + 9, top + size / 2); c.rotate(-Math.PI / 2); text(c, up, 0, 0, { align: 'center' }); c.restore();
    },
  });
  /** The four cases in a table. Each column is a name and what it says of a case. */
  const table = (title, columns, good) => ({
    title, min: 300, max: 460, high: 176,
    draw(c, x, y, w) {
      const X = i => x + 74 + (i + 0.5) / columns.length * (w - 104);
      columns.forEach(([name], i) => text(c, name, X(i), y + 10, { align: 'center', size: 13, most: (w - 104) / columns.length - 4 }));
      CASES.forEach((it, row) => {
        const py = y + 42 + row * 36;
        line(c, [[x, py - 18], [x + w, py - 18]]);
        two(c, x + 4, py - 11, 22, it);
        columns.forEach(([, tell], i) => text(c, tell(it), X(i), py, { align: 'center', paint: colour().text, size: 15 }));
        mark(c, x + w - 14, py, good(it));
      });
    },
  });
  const tiles = (title, { ring, dim = new Set(), press }) => ({
    title, min: 280, max: 520, high: w => w / 5 * 4, press,
    draw(c, x, y, w) {
      const size = w / 5, inner = size - 12;
      model()[0].weights.forEach((its, j) => {
        const px = x + j % 5 * size + 6, py = y + Math.floor(j / 5) * size + 6, gone = dim.has(j);
        c.globalAlpha = gone ? 0.15 : 1;
        cells(c, its, px, py, inner, { full: inner > 90 ? 1.4 : 1.2 });
        c.globalAlpha = 1;
        if (gone) line(c, [[px, py + inner], [px + inner, py]], { paint: colour().ink, wide: 2 });
        fill(c, colour().paper, px, py, 21, 16);
        text(c, String(j + 1), px + 10, py + 8, { align: 'center', size: 13, paint: colour().text });
        if (j === ring) { c.strokeStyle = colour().accent; c.lineWidth = 2.5; c.strokeRect(px - 3, py - 3, inner + 6, inner + 6); }
      });
    },
  });
  const tileAt = (x, y, w) => Math.min(4, Math.floor(y / (w / 5))) * 5 + Math.min(4, Math.floor(x / (w / 5)));
  const gallery = (title, scans, tell) => ({
    title, min: 260, high: w => Math.ceil(scans.length / Math.max(1, Math.floor(w / 44))) * (tell ? 62 : 44) || 30,
    draw(c, x, y, w) { const wide = Math.max(1, Math.floor(w / 44)), high = tell ? 62 : 44; scans.forEach((it, i) => { const px = x + i % wide * 44, py = y + Math.floor(i / wide) * high; cells(c, it.cells, px, py, 38); if (tell) text(c, tell(it), px + 19, py + 48, { align: 'center', size: 13, paint: colour().text }); }); },
  });
  const digits = Array.from({ length: 10 }, (_, d) => d);

  let heard = null; // the test of the last part, which changes only when a neuron is switched
  function exam() {
    if (heard?.off !== off) { const said = without(model(), off).answers(test); heard = { off, good: said.filter((it, i) => it === test[i].digit).length, each: digits.map(d => { const its = test.map((it, i) => [it, said[i]]).filter(([it]) => it.digit === d); return its.filter(([, it]) => it === d).length / its.length; }) }; }
    return heard;
  }
  const votes = () => passed()[shown].layers[0].usedActivation.map((v, j) => v * model()[1].weights[answer][j]);
  let strongest = null;
  const most = () => { if (strongest?.of !== chosen) strongest = { of: chosen, its: practice.map((it, i) => [it, passed()[i].layers[0].usedActivation[chosen]]).filter(([, v]) => v > 0).sort((a, b) => b[1] - a[1]).slice(0, 16).map(([it]) => it) }; return strongest.its; };

  function boxes() {
    if (step === 0) return [
      plane('Shaded where it says yes', (a, b) => own.left * a + own.right * b + own.bias, ({ a, b }) => [a, b], [-0.3, 1.3], ['ink in the left cell', 'ink in the right cell']),
      table('The four cases', [['should say', it => it.yes ? 'yes' : 'no'], ['its sum', it => nice(own_(it))], ['says', it => own_(it) > 0 ? 'yes' : 'no']], it => own_(it) > 0 === it.yes),
    ];
    if (step === 1) return [
      table('The four cases', [['first', it => String(pair(it, second).first)], ['second', it => second ? String(pair(it).other) : 'gone'], ['answer’s sum', it => nice(pair(it, second).sum, 1)], ['says', it => pair(it, second).sum > 0 ? 'yes' : 'no']], it => pair(it, second).sum > 0 === it.yes),
      plane('What the answer sees, shaded for yes', (a, b) => a - 2 * b - 0.5, it => [pair(it, second).first, pair(it, second).other], [-0.4, 2.4], ['first neuron', 'second neuron']),
    ];
    if (step === 2) {
      if (!asked) return [gallery('Some of the examples', practice.slice(0, 20), it => it.digit % 2 ? 'odd' : 'even')];
      const its = tries.get(asked), wrong = test.filter((it, i) => its.said[i] !== (it.digit % 2 === 1)), done = ['one', 'twenty'].filter(it => tries.has(it));
      return [
        { title: 'Right, of the 797 in the test', min: 200, max: 230, high: 210, draw: (c, x, y, w, h) => bars(c, done.map(it => tries.get(it).fresh / test.length), x, y, w, h, { low: 0, high: 1, names: done.map(it => it === 'one' ? 'one neuron' : '20 between'), paint: i => done[i] === asked ? colour().accent : colour().soft, tell: (_, i) => percent(tries.get(done[i]).fresh, test.length) }) },
        gallery(`The ${wrong.length} that ${asked === 'one' ? 'one neuron' : 'the network'} gets wrong`, wrong),
      ];
    }
    if (step === 3) return [
      tiles('Their weights', { ring: chosen, press: (x, y, w) => { chosen = tileAt(x, y, w); looked = true; draw(); } }),
      { title: `What neuron ${chosen + 1} passes on, on average`, min: 280, max: 420, high: 180, draw: (c, x, y, w, h) => bars(c, means()[chosen], x, y, w, h, { names: digits.map(String), low: 0, high: Math.max(0.5, ...means()[chosen]), tell: v => v >= 0.05 ? nice(v, 1) : '' }) },
      gallery(most().length ? 'The scans that it answers to most strongly' : 'No scan makes it speak up', most()),
    ];
    if (step === 4) {
      const its = votes(), { logits, prediction } = passed()[shown];
      return [
        { title: 'The scan', min: 110, max: 170, high: w => w, draw: (c, x, y, w) => cells(c, practice[shown].cells, x, y, w) },
        { title: `The votes of the 20 neurons on the answer ${answer}`, min: 290, high: 210, draw: (c, x, y, w, h) => bars(c, its, x, y, w, h, { names: its.map((_, j) => j % 2 && w < 420 ? '' : String(j + 1)), low: Math.min(-1, ...its), high: Math.max(1, ...its) }) },
        { title: 'What all ten answers come to', min: 290, high: 210, press: (x, y, w) => { answer = Math.min(9, Math.floor(x / w * 10)); voted = true; draw(); }, draw: (c, x, y, w, h) => bars(c, logits, x, y, w, h, { names: digits.map(String), mark: answer, paint: i => i === prediction ? colour().accent : colour().soft, tell: v => nice(v, 0) }) },
      ];
    }
    const { each } = exam();
    return [
      tiles('Press one to switch it off or on', { ring: at, dim: off, press: (x, y, w) => toggle(tileAt(x, y, w)) }),
      { title: 'How much of each digit it reads, in per cent', min: 290, max: 460, high: 210, draw: (c, x, y, w, h) => bars(c, each, x, y, w, h, { low: 0, high: 1, names: digits.map(String), paint: () => colour().soft, tell: v => percent(Math.round(v * 1000), 1000).replace('%', '') }) },
    ];
  }

  function came() {
    if (step === 0) {
      const its = CASES.map(own_), good = solved();
      if (!pulled) return 'Full dots should lie in the shade, and empty ones outside it.';
      return `${good} of 4 are right.${good === 3 ? ` That is the most there is. The sums of the two cases that should be yes come to ${nice(its[1] + its[2])} together, and those of the other two come to ${nice(its[0] + its[3])}. They are always the same. So they can’t both be above nought on one side and not on the other, whatever you pull. One straight line can’t part the full dots from the empty ones.` : ' Full dots should lie in the shade, and empty ones outside it.'}`;
    }
    if (step === 1) return second
      ? 'All four are right. The two in between have moved the dots: both cases with one full cell now stand in the same place, and a straight line parts them from the others. That is what a hidden layer is for. It turns the question into one that a single sum can answer.'
      : 'Without the second neuron, two full cells look like even more of one, and the answer is wrong again.';
    if (step === 2) {
      if (!asked) return '';
      const { fresh, known } = tries.get(asked);
      return `${asked === 'one' ? 'One neuron' : 'With 20 in between, it'} gets ${percent(fresh, test.length)} of the new scans right, and ${percent(known, practice.length)} of those it practised on.${tries.size > 1 ? ' Here the neurons in between help a lot. For reading the ten digits they help only a little, because each digit has a shape of its own. The two networks under Read, trained on other scans, get 1,717 of 1,797 with a hidden layer and 1,707 without.' : ' Now try the other.'}`;
    }
    if (step === 3) {
      const its = means()[chosen], order = digits.slice().sort((a, b) => its[b] - its[a]), awake = passed().filter(it => it.layers[0].usedActivation[chosen] > 0).length;
      if (its[order[0]] < 0.05) return `Neuron ${chosen + 1} speaks up for only ${awake} of the 1,000 scans, and then hardly above nought. Practice never found a use for it.`;
      return `Neuron ${chosen + 1} speaks up for ${number(awake)} of the 1,000 scans, most strongly for ${one(order[0])} and then for ${one(order[1])}. Few of the 20 stand for one digit. Most pick up something that several digits have, and only together do they tell the ten apart.`;
    }
    if (step === 4) {
      const its = votes(), { logits, prediction } = passed()[shown], order = its.map((_, j) => j).sort((a, b) => its[b] - its[a]), up = order[0], down = order.at(-1), digit = practice[shown].digit;
      return `Neuron ${up + 1} speaks for the ${answer} most, with ${signedNice(its[up])}${its[down] < -0.005 ? `, and neuron ${down + 1} against it, with ${signedNice(its[down])}` : ''}. With its bias of ${nice(model()[1].bias[answer])}, the ${answer} comes to ${nice(logits[answer])}. ${answer === prediction ? 'No other answer gets more, so this is what the network says' : `The ${prediction} gets more, ${nice(logits[prediction])}, so the network says ${prediction}`}${prediction === digit ? ', and it is right.' : `. But the writer meant ${one(digit)}.`}`;
    }
    const { good } = exam(), all = right(network(practice), test);
    if (!off.size) return `With all 20 it reads ${good} of the 797 new scans.`;
    const names = [...off].sort((a, b) => a - b).map(j => j + 1), lost = all - good;
    return `Without ${names.length === 1 ? `neuron ${names[0]}` : names.length > 5 ? `${names.length} of its neurons` : `neurons ${names.slice(0, -1).join(', ')} and ${names.at(-1)}`} it reads ${good} of 797 instead of ${all}. ${lost < 4 ? 'It hardly misses that. Some neurons found nothing to do in practice.' : `That costs it ${lost} scans, and not evenly: see which digits suffer. The others can’t take over, because the weights were found with all 20 in place.`}`;
  }

  function toggle(j) { at = j; off = new Set(off); if (!off.delete(j)) off.add(j); cut = true; draw(); }
  const pull = (name, key) => slider(name, { min: -2, max: 2, step: 0.1, get: () => own[key], set(v) { own = { ...own, [key]: v }; pulled = true; draw(); }, show: v => nice(v, 1) });
  const ask = kind => { if (!tries.has(kind)) tries.set(kind, oddOrEven(kind, practice, test)); asked = kind; draw(); };
  const controls = () => [
    () => [pull('Left weight', 'left'), pull('Right weight', 'right'), pull('Bias', 'bias')],
    () => [button(second ? 'Take the second one away' : 'Put it back', () => { second = !second; parted = true; draw(); }, { main: !parted })],
    () => [button('One neuron', () => ask('one'), { on: asked === 'one' }), button('20 in between', () => ask('twenty'), { on: asked === 'twenty' })],
    () => [button('Previous neuron', () => { chosen = (chosen + 19) % 20; looked = true; draw(); }), button('Next neuron', () => { chosen = (chosen + 1) % 20; looked = true; draw(); })],
    () => [words('The answer'), ...digits.map(d => button(d, () => { answer = d; voted = true; draw(); }, { digit: true, on: d === answer })), button('Another scan', () => { shown = Math.floor(Math.random() * practice.length); answer = passed()[shown].prediction; draw(); })],
    () => [Object.assign(button('Switch them all on', () => { off = new Set(); draw(); }), { disabled: !off.size })],
  ][step]();

  return {
    boxes, came, controls,
    go(to) { step = to; },
    kind: () => [second, parted, asked, answer, off.size > 0].join(),
    done: () => [solved() === 3 && pulled, parted, tries.size > 1, looked, voted, cut][step],
    seen: () => [
      () => `The four cases of two cells: ${CASES.map(it => `${it.a ? 'full' : 'empty'} and ${it.b ? 'full' : 'empty'}, sum ${nice(own_(it))}, says ${own_(it) > 0 ? 'yes' : 'no'}`).join('; ')}`,
      () => `The four cases, by what the two neurons pass on: ${CASES.map(it => `${it.a ? 'full' : 'empty'} and ${it.b ? 'full' : 'empty'}, says ${pair(it, second).sum > 0 ? 'yes' : 'no'}`).join('; ')}`,
      () => asked ? 'How much each gets right, and the scans that it gets wrong' : 'Twenty scans, each marked odd or even',
      () => `20 hidden neurons. Neuron ${chosen + 1} is picked. For the digits 0 to 9 it passes on ${means()[chosen].map(v => nice(v, 1)).join(', ')} on average`,
      () => `The votes of the 20 neurons on the answer ${answer}, and the ten sums: ${passed()[shown].logits.map((v, d) => `${d} gets ${nice(v, 1)}`).join(', ')}`,
      () => `20 hidden neurons. You are on neuron ${at + 1}, which is ${off.has(at) ? 'off' : 'on'}`,
    ][step](),
    keys: () => step === 3 ? 'The arrow keys go from one to the next' : step === 5 ? 'The arrow keys go from one to the next, and space switches it' : '',
    key(key) {
      if (step !== 3 && step !== 5) return false;
      const to = walk(key, step === 3 ? chosen : at, 5, 20);
      if (to !== null) { if (step === 3) { chosen = to; looked = true; } else at = to; draw(); return true; }
      if (step === 5 && (key === ' ' || key === 'Enter')) { toggle(at); return true; }
      return false;
    },
    tick: () => false,
    rest() {},
  };
}
