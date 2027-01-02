// A digit network that learns, fast enough to be watched: the same gradient as digitBatchGradient, which the tests hold it to, in plain sums. That one is the
// reference and keeps every sum exact to almost the last place. This one rounds as ordinary code does and is some hundred times faster.
import { digitModel } from './digits.js';

const INPUTS = 64, CLASSES = 10, LIMIT = 20; // no number of a model goes beyond the last, as in digits.js

/** The scans as they can be learned from: 64 whole numbers from 0 to 16 each, and a digit. */
function checked(scans) {
  if (!Array.isArray(scans) || !scans.length) throw new RangeError('scans');
  for (const it of scans) {
    if (!Array.isArray(it?.cells) || it.cells.length !== INPUTS || !it.cells.every(a => Number.isInteger(a) && a >= 0 && a <= 16)) throw new RangeError('scan');
    if (!Number.isInteger(it.digit) || it.digit < 0 || it.digit >= CLASSES) throw new RangeError('digit');
  }
  return scans;
}

/** Numbers from 0 up to 1 from a seed, the same on every machine (mulberry32). */
export function seeded(seed) {
  if (!Number.isInteger(seed) || seed < 0 || seed > 0xffffffff) throw new RangeError('seed');
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** Reads the scans of data/digits/scans.txt: lines of 64 marks, 0 to 9 and a to g for 0 to 16, then the digit. Lines that begin with # are words. */
export function readScans(text) {
  const lines = String(text).split(/\r?\n/).filter(line => line && !line.startsWith('#'));
  if (!lines.length || lines.length > 4000) throw new RangeError('scans');
  return lines.map(line => {
    if (!/^[0-9a-g]{64}[0-9]$/.test(line)) throw new RangeError('scan');
    return { cells: Array.from(line.slice(0, 64), mark => parseInt(mark, 17)), digit: Number(line[64]) };
  });
}

export class DigitLearner {
  #w; #b; #v; #c; #hidden; #random; #scans; #order = []; #next = 0;
  steps = 0;

  /** `scans` are what it practises on, as readScans gives them. The weights start at random: normal numbers of variance 2/inputs, and no bias. With a `model`
   *  of two layers it starts from that one's numbers instead. */
  constructor({ scans, hidden = 20, seed = 1, model = null }) {
    if (model) { model = digitModel(model); if (model.length !== 2 || model[0].weights[0].length !== INPUTS || model[1].weights.length !== CLASSES) throw new RangeError('model'); hidden = model[0].weights.length; }
    if (!Number.isInteger(hidden) || hidden < 1 || hidden > 20) throw new RangeError('hidden');
    checked(scans);
    this.#hidden = hidden;
    this.#random = seeded(seed);
    this.#scans = scans.map(({ cells, digit }) => ({ x: Float64Array.from(cells, a => a / 16), digit }));
    const normal = () => Math.sqrt(-2 * Math.log(1 - this.#random())) * Math.cos(2 * Math.PI * this.#random());
    this.#w = Float64Array.from({ length: hidden * INPUTS }, () => normal() * Math.sqrt(2 / INPUTS));
    this.#b = new Float64Array(hidden);
    this.#v = Float64Array.from({ length: CLASSES * hidden }, () => normal() * Math.sqrt(2 / hidden));
    this.#c = new Float64Array(CLASSES);
    if (model) [this.#w, this.#b, this.#v, this.#c] = model.flatMap(({ weights, bias }) => [Float64Array.from(weights.flat()), Float64Array.from(bias)]);
  }

  get model() {
    const rows = (all, wide) => Array.from({ length: all.length / wide }, (_, i) => Array.from(all.subarray(i * wide, (i + 1) * wide)));
    return digitModel([{ weights: rows(this.#w, INPUTS), bias: Array.from(this.#b) }, { weights: rows(this.#v, this.#hidden), bias: Array.from(this.#c) }]);
  }
  /** Times round all its scans. */
  get rounds() { return this.#seen / this.#scans.length; }
  #seen = 0;

  #run(x, h, p) {
    const n = this.#hidden;
    for (let j = 0; j < n; j++) {
      let sum = this.#b[j];
      for (let k = 0, at = j * INPUTS; k < INPUTS; k++) sum += this.#w[at + k] * x[k];
      h[j] = sum > 0 ? sum : 0;
    }
    let most = -Infinity, all = 0;
    for (let i = 0; i < CLASSES; i++) {
      let sum = this.#c[i];
      for (let j = 0, at = i * n; j < n; j++) sum += this.#v[at + j] * h[j];
      p[i] = sum;
      most = Math.max(most, sum);
    }
    for (let i = 0; i < CLASSES; i++) all += p[i] = Math.exp(p[i] - most);
    for (let i = 0; i < CLASSES; i++) p[i] /= all;
  }

  /** One step downhill on the mean loss of the next `batch` scans. They come in a new random order each time round. A step that would take a number beyond 20 is
   *  not taken: it throws a RangeError, and the network stays as it was. */
  step(rate, batch = 32) {
    if (!(rate > 0 && rate <= 1)) throw new RangeError('rate');
    if (!Number.isInteger(batch) || batch < 1 || batch > 64) throw new RangeError('batch');
    const n = this.#hidden, count = Math.min(batch, this.#scans.length), h = new Float64Array(n), p = new Float64Array(CLASSES), back = new Float64Array(n);
    const dw = new Float64Array(this.#w.length), db = new Float64Array(n), dv = new Float64Array(this.#v.length), dc = new Float64Array(CLASSES), used = [];
    for (let m = 0; m < count; m++) {
      if (this.#next >= this.#order.length) {
        this.#order = this.#scans.map((_, i) => i);
        for (let i = this.#order.length - 1; i > 0; i--) { const j = Math.floor(this.#random() * (i + 1)); [this.#order[i], this.#order[j]] = [this.#order[j], this.#order[i]]; }
        this.#next = 0;
      }
      used.push(this.#order[this.#next]);
      const { x, digit } = this.#scans[this.#order[this.#next++]];
      this.#run(x, h, p);
      back.fill(0);
      for (let i = 0; i < CLASSES; i++) {
        const off = p[i] - (i === digit ? 1 : 0);
        dc[i] += off;
        for (let j = 0, at = i * n; j < n; j++) { dv[at + j] += off * h[j]; back[j] += off * this.#v[at + j]; }
      }
      for (let j = 0; j < n; j++) if (h[j] > 0) {
        db[j] += back[j];
        for (let k = 0, at = j * INPUTS; k < INPUTS; k++) dw[at + k] += back[j] * x[k];
      }
    }
    const all = [[this.#w, dw], [this.#b, db], [this.#v, dv], [this.#c, dc]];
    for (const [its, by] of all) for (let i = 0; i < its.length; i++) if (!(Math.abs(by[i] = its[i] - rate * by[i] / count) <= LIMIT)) throw new RangeError('step');
    for (const [its, by] of all) its.set(by);
    this.#seen += count;
    this.steps++;
    return used;
  }

  /** The digit that it reads in each of `scans`. */
  answers(scans) {
    const h = new Float64Array(this.#hidden), p = new Float64Array(CLASSES);
    return scans.map(({ cells }) => { this.#run(cells.map(a => a / 16), h, p); return p.indexOf(Math.max(...p)); });
  }

  /** How it does on `scans`: the share it gets right, and the mean loss, −ln of the chance that it gives the right digit. */
  check(scans) {
    if (!scans.length) throw new RangeError('scans');
    const h = new Float64Array(this.#hidden), p = new Float64Array(CLASSES);
    let right = 0, loss = 0;
    for (const { cells, digit } of scans) {
      this.#run(cells.map(a => a / 16), h, p);
      if (p.indexOf(Math.max(...p)) === digit) right++;
      loss -= Math.log(Math.max(p[digit], Number.MIN_VALUE));
    }
    return { right: right / scans.length, loss: loss / scans.length };
  }
}

/** One neuron by itself, which learns to say yes to some scans and no to the others: yes where its sum is above 0. It starts from nothing but zeros, and each step
 *  goes downhill on the mean loss of all its scans, −ln of the chance 1/(1 + e^−sum) that it gives the right word. */
export class NeuronLearner {
  #x; #yes;
  steps = 0; weights = new Array(INPUTS).fill(0); bias = 0;
  constructor({ scans, yes }) {
    if (typeof yes !== 'function') throw new RangeError('yes');
    this.#x = checked(scans).map(({ cells }) => Float64Array.from(cells, a => a / 16));
    this.#yes = scans.map(it => yes(it) ? 1 : 0);
  }
  step(rate = 1) {
    if (!(rate > 0 && rate <= 1)) throw new RangeError('rate');
    const by = new Float64Array(INPUTS), w = Float64Array.from(this.weights), b = this.bias, its = this.#x, yes = this.#yes, n = its.length;
    let all = 0;
    for (let i = 0; i < n; i++) {
      const x = its[i];
      let sum = b;
      for (let k = 0; k < INPUTS; k++) sum += w[k] * x[k];
      const off = 1 / (1 + Math.exp(-sum)) - yes[i];
      all += off;
      for (let k = 0; k < INPUTS; k++) by[k] += off * x[k];
    }
    this.weights = this.weights.map((w, k) => w - rate * by[k] / n);
    this.bias -= rate * all / n;
    this.steps++;
  }
  /** Its sum for each of `scans`. */
  sums(scans) { return scans.map(({ cells }) => cells.reduce((sum, a, k) => sum + this.weights[k] * a / 16, this.bias)); }
}
