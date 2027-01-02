import { DigitEditor, DigitLearner, countDots, digitForward, parseDigitModel, plainDots, readScans, scanDots } from '../../js/probability/index.js';
import { DIGITS, begun, placed } from './hand.js';
import { hoverHelp } from './help.js';
import { INPUTS, length, passAt, running, stops } from './pass.js';
import { SURE, TRIES } from './tries.js';
import { a as one } from './lessons.js';
import { tutorial } from './tutorial.js';

const byId = id => document.getElementById(id);
const demo = document.querySelector('.demo');
const [pad, seen, strip, links, map, sumPlot, curve, time] = ['pad', 'seen', 'strip', 'links', 'map', 'sum', 'curve', 'time'].map(byId);
const query = new URLSearchParams(location.search);
const PEN = 0.08; // the width of the pen, against the side of the pad
const PRACTICE = 1000; // the first scans are for practice, and the other 797 are never practised on
const ENOUGH = 20000; // steps, after which learning stops by itself
const KEPT = 60; // states that Undo goes back to

const file = name => fetch(new URL(`../../data/digits/${name.replace(/\.\w+$/, '.csv')}`, import.meta.url)).then(it => { if (!it.ok) throw new Error(`${name} did not come`); return it.text(); });
let trained, scans, ready = false;

// ---- what the lab is doing ----

/** Everything that Undo brings back. Nothing in it is ever changed in place. */
const PLAIN = { net: 'mlp', strokes: [], cells: null, scan: null, fit: true, edits: [], held: [] };
let now = { ...PLAIN };
let past = [], future = [];
let mode = 'read', shows = 'finds', chosen = { layer: 0, row: 0 }, part = 27;
let clock = Infinity, playing = false, speed = 1, goal = Infinity; // where the digit is on its way, in seconds, and where it stops
let show = null; // the pen that writes by itself until a hand takes over
let aside = null; // the network under Read, with its changes and its Undo, while somebody is at Learn
let tooLong = false; // learning stopped, because a step would have taken a number out of hand
let learner = null, learning = false, pace = 60, owed = 0, record = [], setup = { amount: PRACTICE, neurons: 20, rate: 0.3, seed: 1 };
let model, plain, forward, before, cells; // worked out from the above by think()

const two = () => model.length === 2;
const sameEdit = (a, b) => a[0] === b[0] && a[1] === b[1] && a[2] === b[2];
const altered = () => mode === 'read' && (now.edits.length > 0 || now.held.length > 0);

function keep() {
  past.push(now);
  if (past.length > KEPT) past.shift();
  future = [];
}
/** Changes the state, and lets the network answer at once. */
function set(change, { undo = true } = {}) {
  if (undo) keep();
  now = { ...now, ...change };
  think();
}
const settle = () => { playing = false; clock = goal = Infinity; };

/** The numbers that the network gets, and all that it makes of them. */
function think() {
  cells = now.cells ?? countDots((now.fit ? scanDots : plainDots)(now.strokes, PEN));
  plain = mode === 'learn' ? learner.model : trained[now.net];
  if (mode === 'read' && now.edits.length) {
    const editor = new DigitEditor(plain);
    for (const [layer, row, column, value] of now.edits) editor.edit(layer, row, column, value);
    model = editor.model;
  } else model = plain;
  const x = cells.map(a => a / 16), held = two() && now.held.length ? now.held.map(j => [j, 0]) : null;
  forward = digitForward(model, x, held);
  before = mode === 'read' && altered() ? digitForward(plain, x) : null;
  const { layer, row } = chosen;
  if (!two() && layer === 0) chosen = { layer: 0, row: Math.min(row, 9) };
  if (layer >= model.length) chosen = { layer: model.length - 1, row: Math.min(row, 9) };
  if (chosen.row >= model[chosen.layer].weights.length) chosen = { ...chosen, row: 0 };
  part = Math.min(part, model[chosen.layer].weights[0].length - 1);
  draw();
}

// ---- colours ----

let colour;
function paints() {
  const style = getComputedStyle(demo), c = Object.assign(document.createElement('canvas'), { width: 1, height: 1 }).getContext('2d', { willReadFrequently: true });
  const rgb = it => { c.clearRect(0, 0, 1, 1); c.fillStyle = it; c.fillRect(0, 0, 1, 1); return [...c.getImageData(0, 0, 1, 1).data].slice(0, 3); };
  const read = name => style.getPropertyValue('--' + name).trim();
  colour = Object.fromEntries(['for', 'against', 'ink', 'text', 'soft', 'line', 'edge', 'well', 'paper', 'accent', 'sans'].map(name => [name, read(name)]));
  colour.rgb = Object.fromEntries(['for', 'against', 'ink', 'well'].map(name => [name, rgb(colour[name])]));
}
const mix = (a, b, s) => a.map((v, i) => Math.round(v + (b[i] - v) * s));
/** From the ground through to orange for what speaks for, and to blue for what speaks against. `full` is the value with the whole colour. */
const signed = (value, full) => mix(colour.rgb.well, value < 0 ? colour.rgb.against : colour.rgb.for, Math.min(1, Math.abs(value) / full) ** 0.7);
const grey = cell => mix(colour.rgb.well, colour.rgb.ink, (cell / 16) ** 0.9);
const css = ([r, g, b]) => `rgb(${r} ${g} ${b})`;
const FULL = { weight: 2, product: 1.6 };

// ---- pictures ----

function sheet(canvas, high) {
  const ratio = Math.min(3, devicePixelRatio || 1), width = canvas.clientWidth, height = high ?? canvas.clientHeight;
  const [w, h] = [Math.max(1, Math.round(width * ratio)), Math.max(1, Math.round(height * ratio))];
  if (canvas.width !== w || canvas.height !== h) Object.assign(canvas, { width: w, height: h });
  const c = canvas.getContext('2d');
  c.setTransform(w / Math.max(1, width), 0, 0, h / Math.max(1, height), 0, 0);
  c.clearRect(0, 0, width, height);
  return { c, width, height };
}

function drawPad() {
  const { c, width } = sheet(pad);
  if (now.scan !== null || (now.cells && !now.strokes.length)) {
    const size = width / 8;
    cells.forEach((a, i) => { c.fillStyle = css(grey(a)); c.fillRect(i % 8 * size, Math.floor(i / 8) * size, size + 0.5, size + 0.5); });
    return;
  }
  Object.assign(c, { strokeStyle: colour.ink, fillStyle: colour.ink, lineWidth: PEN * width, lineCap: 'round', lineJoin: 'round' });
  c.globalAlpha = now.cells ? 0.3 : 1; // the numbers were changed by hand since, so they no longer come from this drawing
  for (const stroke of now.strokes) {
    c.beginPath();
    c.moveTo(stroke[0][0] * width, stroke[0][1] * width);
    for (const [x, y] of stroke.length > 1 ? stroke.slice(1) : stroke) c.lineTo(x * width, y * width);
    c.stroke();
  }
}

let cursor = 27; // the cell that the keyboard is on
function drawSeen(at) {
  const { c, width } = sheet(seen), size = width / 8;
  cells.forEach((a, i) => { c.fillStyle = css(grey(a)); c.fillRect(i % 8 * size, Math.floor(i / 8) * size, size - 0.7, size - 0.7); });
  const ring = (i, paint, wide) => { c.strokeStyle = paint; c.lineWidth = wide; c.strokeRect(i % 8 * size + wide / 2, Math.floor(i / 8) * size + wide / 2, size - wide - 0.5, size - wide - 0.5); };
  if (at.phase === 'weigh' && !at.done && at.n < INPUTS) ring(at.n, colour.for, 2.5);
  else if (chosen.layer === 0) ring(part, colour.accent, 2);
  if (document.activeElement === seen && seen.matches(':focus-visible')) ring(cursor, colour.ink, 2.5);
}

/** The same 64 numbers in one line, as the network has them: it doesn't know which cells are neighbours. */
function drawStrip(at) {
  const { c, width, height } = sheet(strip), across = width > height, size = (across ? width : height) / INPUTS;
  cells.forEach((a, i) => { c.fillStyle = css(grey(a)); if (across) c.fillRect(i * size, 0, size + 0.3, height); else c.fillRect(0, i * size, width, size + 0.3); });
  c.strokeStyle = colour.edge;
  c.lineWidth = 1;
  c.strokeRect(0.5, 0.5, width - 1, height - 1);
  if (at.phase === 'weigh' && !at.done && at.n < INPUTS) {
    c.strokeStyle = colour.for;
    c.lineWidth = 2;
    if (across) c.strokeRect(at.n * size - 1, 1, size + 2, height - 2); else c.strokeRect(1, at.n * size - 1, width - 2, size + 2);
  }
}

/** What the map of a neuron of the first layer shows in cell k, at this moment of the way: [value, the value with the whole colour]. */
function inMap(row, k, at) {
  const w = model[0].weights[row][k];
  if (mode === 'learn' || shows === 'seeks' || !cells.some(Boolean)) return [w, FULL.weight];
  if (at.phase === 'weigh' && k >= at.n) return [w * 0.25, FULL.weight];
  return [w * cells[k] / 16, FULL.product];
}

function drawTiles(at) {
  const image = new ImageData(8, 8), box = byId('hidden');
  const most = Math.max(1e-9, ...(two() ? forward.layers[0].usedActivation : forward.logits.map(Math.abs)), 4);
  for (const tile of box.children) {
    const row = Number(tile.dataset.row);
    for (let k = 0; k < INPUTS; k++) image.data.set([...signed(...inMap(row, k, at)), 255], 4 * k);
    tile.querySelector('canvas').getContext('2d').putImageData(image, 0, 0);
    const it = two() ? at.hidden[row] : { sum: at.scores[row], out: null };
    const fade = at.phase === 'pass' && it.sum < 0 ? it.sum * (1 - at.part) : two() && it.out !== null ? (now.held.includes(row) ? 0 : Math.max(0, it.sum)) : it.sum;
    bar(tile.querySelector('.sum i'), fade / most);
    tile.style.setProperty('--on', two() ? (it.out === null ? 0 : Math.min(1, it.out / most)).toFixed(3) : '0');
    const off = two() && now.held.includes(row);
    tile.classList.toggle('off', off);
    tile.setAttribute('aria-pressed', chosen.layer === 0 && chosen.row === row);
    const name = two() ? `Hidden neuron ${row + 1}` : `The map of the answer ${row}`;
    tile.setAttribute('aria-label', `${name}${off ? ', switched off' : two() ? `, passes on ${nice(forward.layers[0].usedActivation[row])}` : `, score ${nice(forward.logits[row])}`}`);
  }
}
/** A bar from the middle: to the right in orange for a positive share of the room, to the left in blue for a negative one. */
function bar(it, share) {
  const s = Math.max(-1, Math.min(1, share));
  it.style.left = `${50 + Math.min(0, s) * 50}%`;
  it.style.width = `${Math.abs(s) * 50}%`;
  it.style.background = s < 0 ? 'var(--against)' : 'var(--for)';
}

const percent = share => share > 0.995 && share < 1 - 1e-9 ? '>99' : share > 0 && share < 0.005 ? '<1' : (100 * share).toFixed(0);
function drawAnswers(at) {
  const most = Math.max(8, ...forward.logits.map(Math.abs)), best = at.shares ? at.shares.indexOf(Math.max(...at.shares)) : -1;
  [...byId('answers').children].forEach((it, i) => {
    bar(it.querySelector('.score i'), at.scores ? at.scores[i] / most : 0);
    const share = at.shares?.[i] ?? 0, fill = it.querySelector('.share i'), was = it.querySelector('.share u');
    fill.style.width = `${share * 100}%`;
    it.style.setProperty('--part', `${share * 100}%`);
    was.hidden = !before || !at.done;
    if (before) { was.style.left = `${before.probabilities[i] * 100}%`; it.style.setProperty('--was', `${before.probabilities[i] * 100}%`); }
    it.querySelector('.number').innerHTML = at.shares ? `${percent(share).replace(/[<>]/, sign => sign === '<' ? '&lt;' : '&gt;')}<small>%</small>` : '';
    it.classList.toggle('best', at.done && i === best && cells.some(Boolean));
    it.setAttribute('aria-pressed', chosen.layer === model.length - 1 && chosen.row === i);
    it.setAttribute('aria-label', `The answer ${i}: score ${nice(forward.logits[i])}, share ${percent(forward.probabilities[i])}%`);
  });
}

/** Lines from every cell to every neuron and on to every answer, as strong as what goes along them. */
let places = null;
function measure() {
  const net = links.parentElement.getBoundingClientRect(), of = it => { const r = it.getBoundingClientRect(); return { x: r.left - net.left, y: r.top - net.top, w: r.width, h: r.height }; };
  places = { strip: of(strip), tiles: [...byId('hidden').children].map(it => of(it.querySelector('canvas'))), answers: [...byId('answers').children].map(of) };
  places.tall = places.tiles.length > 0 && places.answers[0].y > places.tiles.at(-1).y; // one under the other, on a phone
}
function drawLinks(at) {
  const { c } = sheet(links);
  if (!places) measure();
  const { strip: from, tiles, answers, tall } = places, x = forward.layers[0].input, start = k => tall ? [from.x + (k + 0.5) / INPUTS * from.w, from.y + from.h] : [from.x + from.w, from.y + (k + 0.5) / INPUTS * from.h];
  const line = (ax, ay, bx, by, value, full, strong) => {
    const s = Math.min(1, Math.abs(value) / full);
    if (s < 0.04 && !strong) return;
    c.strokeStyle = value < 0 ? colour.against : colour.for;
    c.globalAlpha = strong ? 0.35 + 0.65 * s : 0.05 + 0.4 * s * s;
    c.lineWidth = strong ? 1 + 3 * s : 0.5 + 1.5 * s;
    c.setLineDash(value < 0 && strong ? [5, 4] : []);
    c.beginPath();
    c.moveTo(ax, ay);
    if (tall) c.bezierCurveTo(ax, (ay + by) / 2, bx, (ay + by) / 2, bx, by); else c.bezierCurveTo((ax + bx) / 2, ay, (ax + bx) / 2, by, bx, by);
    c.stroke();
  };
  const reach = at.phase === 'weigh' ? at.n : INPUTS, newest = at.phase === 'weigh' && !at.done;
  tiles.forEach((to, row) => {
    const strong = chosen.layer === 0 && chosen.row === row;
    for (let k = 0; k < reach; k++) {
      if (!x[k]) continue;
      const value = model[0].weights[row][k] * x[k], fresh = newest && k >= reach - 3;
      if (!strong && !fresh && Math.abs(value) < 0.35) continue;
      line(...start(k), tall ? to.x + to.w / 2 : to.x, tall ? to.y : to.y + to.h / 2, fresh ? value * 2 : value, strong ? 1.6 : fresh ? 1.2 : 3, strong);
    }
  });
  const best = forward.prediction, into = (i, side) => tall ? [answers[i].x + answers[i].w / 2, answers[i].y] : [answers[i].x + side, answers[i].y + answers[i].h / 2];
  if (!two()) {
    if (at.scores) tiles.forEach((it, i) => line(tall ? it.x + it.w / 2 : it.x + it.w, tall ? it.y + it.h : it.y + it.h / 2, ...into(i, 0), at.scores[i], 12, chosen.row === i));
  } else if (at.scores) {
    const out = forward.layers[0].usedActivation, done = at.phase === 'add' ? at.n : out.length;
    for (let j = 0; j < done; j++) for (let i = 0; i < 10; i++) {
      const value = model[1].weights[i][j] * out[j], strong = chosen.layer === 1 ? chosen.row === i : at.done && best === i && cells.some(Boolean);
      if (out[j]) line(tall ? tiles[j].x + tiles[j].w / 2 : tiles[j].x + tiles[j].w, tall ? tiles[j].y + tiles[j].h : tiles[j].y + tiles[j].h / 2, ...into(i, 0), value, strong ? 6 : 7, strong);
    }
  }
  c.globalAlpha = 1;
  c.setLineDash([]);
}

const nice = a => { const text = Math.abs(a) >= 100 ? a.toFixed(0) : a.toFixed(2); return (Number(text) === 0 ? text.replace('-', '') : text).replace('-', '−'); };
const round = span => { const ten = 10 ** Math.floor(Math.log10(span / 3)); return [1, 2, 5, 10].map(a => a * ten).find(a => span / a <= 4); };

/** The neuron that is picked: its map, and its sum growing part by part. */
function drawInside(at) {
  const { layer, row } = chosen, first = layer === 0, { weights, bias } = model[layer], input = forward.layers[layer].input, weight = weights[row][part];
  map.hidden = !first;
  if (first) {
    const { c, width } = sheet(map), size = width / 8;
    for (let k = 0; k < INPUTS; k++) {
      const [value, full] = inMap(row, k, at), x = k % 8 * size, y = Math.floor(k / 8) * size;
      c.fillStyle = css(signed(value, full));
      c.fillRect(x, y, size - 0.7, size - 0.7);
      if (Math.abs(value) > 0.25 * full) { // a sign as well as a colour
        c.strokeStyle = colour.paper;
        c.lineWidth = 1.5;
        c.beginPath();
        c.moveTo(x + size * 0.36, y + size / 2); c.lineTo(x + size * 0.64, y + size / 2);
        if (value > 0) { c.moveTo(x + size / 2, y + size * 0.36); c.lineTo(x + size / 2, y + size * 0.64); }
        c.stroke();
      }
    }
    c.strokeStyle = colour.accent;
    c.lineWidth = 2.5;
    c.strokeRect(part % 8 * size + 1, Math.floor(part / 8) * size + 1, size - 2.7, size - 2.7);
  }
  const its = { weights: weights[row], bias: bias[row], input, preActivation: forward.layers[layer].preActivation[row] }, sums = running(its), count = sums.length - 1;
  const { c, width, height } = sheet(sumPlot, 150), left = 40, right = width - 10, top = 26, low = height - 22;
  let [a, b] = [Math.min(0, ...sums), Math.max(0, ...sums)];
  if (b - a < 2) { a -= 1; b += 1; }
  const X = n => left + n / count * (right - left), Y = v => low - (v - a) / (b - a) * (low - top);
  c.font = `13px ${colour.sans}`;
  c.fillStyle = colour.text;
  c.fillText('The sum so far', 8, 16);
  c.textAlign = 'right';
  c.fillStyle = colour.soft;
  const step = round(b - a);
  for (let v = Math.ceil(a / step) * step; v <= b + 1e-9; v += step) {
    c.fillText(String(Math.round(v * 10) / 10).replace('-', '−'), left - 7, Y(v) + 4);
    c.strokeStyle = Math.abs(v) < 1e-9 ? colour.edge : colour.line;
    c.lineWidth = 1;
    c.beginPath(); c.moveTo(left, Y(v)); c.lineTo(right, Y(v)); c.stroke();
  }
  c.fillText(first ? 'cell 64' : `neuron ${count}`, right, height - 6);
  c.textAlign = 'left';
  c.fillText('bias', left, height - 6);
  const phase = first ? 'weigh' : 'add', begunYet = first || at.scores !== null, upTo = at.phase === phase && !at.done ? at.n : begunYet ? count : 0;
  c.lineWidth = 2.2;
  for (let n = 1; n <= upTo; n++) {
    c.strokeStyle = sums[n] === sums[n - 1] ? colour.soft : sums[n] < sums[n - 1] ? colour.against : colour.for;
    c.beginPath(); c.moveTo(X(n - 1), Y(sums[n - 1])); c.lineTo(X(n), Y(sums[n])); c.stroke();
  }
  c.fillStyle = colour.ink;
  c.beginPath(); c.arc(X(upTo), Y(sums[upTo]), 4, 0, 7); c.fill();
  c.strokeStyle = colour.accent;
  c.lineWidth = 1;
  c.setLineDash([3, 3]);
  c.beginPath(); c.moveTo(X(part + 0.5), top); c.lineTo(X(part + 0.5), low); c.stroke();
  c.setLineDash([]);

  const z = its.preActivation, off = first && two() && now.held.includes(row);
  setText('who', first && two() ? `Hidden neuron ${row + 1}` : `The answer ${row}`);
  setText('formula', first && two() ? (off ? `Its sum is ${nice(z)}, but it is switched off and passes on 0.` : z > 0 ? `Its sum is ${nice(z)}, and it passes that on.` : `Its sum is ${nice(z)}. That is below nought, so it passes on 0.`) : `Its score is ${nice(z)}.`);
  const range = byId('part');
  range.max = count - 1;
  range.value = part;
  setText('partname', first ? 'Cell' : 'From neuron');
  range.parentElement.querySelector('output').value = first ? `row ${Math.floor(part / 8) + 1}, column ${part % 8 + 1}` : String(part + 1);
  setText('product', first ? `${cells[part]}/16 ink × ${nice(weight)} = ${nice(weight * input[part])}` : `${nice(input[part])} passed on × ${nice(weight)} = ${nice(weight * input[part])}`);
  for (const [id, value] of [['weight', weight], ['bias', bias[row]]]) { byId(id).value = value; byId(id).closest('.control').querySelector('output').value = nice(value); }
  const silence = byId('silence');
  silence.hidden = mode === 'learn' || !first || !two();
  setText('silence', off ? 'Switch it on' : 'Switch it off');
  silence.setAttribute('aria-pressed', off);
  map.setAttribute('aria-label', `What ${two() ? `hidden neuron ${row + 1}` : `the answer ${row}`} ${mode === 'learn' || shows === 'seeks' ? 'looks for' : 'finds'} in each of the 64 cells`);
  sumPlot.setAttribute('aria-label', `The sum grows from the bias, ${nice(bias[row])}, over its ${count} parts to ${nice(z)}`);
}

/** How many scans the learner gets right, against the steps it has made, on an axis of powers of ten. */
function drawCurve() {
  const { c, width, height } = sheet(curve, 200), left = 44, right = width - 12, top = 42, low = height - 38;
  const most = Math.max(100, ...record.map(it => it.steps)), X = n => left + Math.log10(1 + n) / Math.log10(1 + most) * (right - left), Y = s => low - s * (low - top);
  c.font = `13px ${colour.sans}`;
  c.textAlign = 'right';
  for (const s of [0, 0.5, 1]) {
    c.fillStyle = colour.soft;
    c.fillText(`${s * 100}%`, left - 7, Y(s) + 4);
    c.strokeStyle = colour.line;
    c.lineWidth = 1;
    c.beginPath(); c.moveTo(left, Y(s)); c.lineTo(right, Y(s)); c.stroke();
  }
  c.strokeStyle = colour.edge;
  c.setLineDash([2, 4]);
  c.beginPath(); c.moveTo(left, Y(0.1)); c.lineTo(right, Y(0.1)); c.stroke(); // one in ten is right by chance
  c.setLineDash([]);
  c.textAlign = 'center';
  c.fillStyle = colour.soft;
  for (const n of [1, 10, 100, 1000, 10000]) if (n <= most) c.fillText(n.toLocaleString('en-GB'), Math.min(right - 12, X(n)), low + 16);
  c.textAlign = 'right';
  c.fillText('steps', right, height - 5);
  c.textAlign = 'left';
  const names = [['practised', colour.soft, [5, 4], 'practice'], ['never seen', colour.for, [], 'unseen']];
  names.forEach(([name, paint, dash, key], i) => {
    c.strokeStyle = paint;
    c.lineWidth = 2.2;
    c.setLineDash(dash);
    c.beginPath();
    record.forEach((it, n) => n ? c.lineTo(X(it.steps), Y(it[key])) : c.moveTo(X(it.steps), Y(it[key])));
    c.stroke();
    const x = 12 + i * 110;
    c.beginPath(); c.moveTo(x, 16); c.lineTo(x + 22, 16); c.stroke();
    c.setLineDash([]);
    c.fillStyle = colour.text;
    c.fillText(name, x + 28, 20);
  });
  const last = record.at(-1);
  setText('learnt', last ? `After ${last.steps.toLocaleString('en-GB')} step${last.steps === 1 ? '' : 's'}: ${(100 * last.unseen).toFixed(0)}% of the ${scans.length - PRACTICE} scans that it has never seen, and ${(100 * last.practice).toFixed(0)}% of those it practises on. Guessing gets about 10%.${tooLong ? ' It stopped here, because its numbers grew out of hand. That happens when the steps are too long. Make them shorter, or start over.' : ''}` : '');
  curve.setAttribute('aria-label', byId('learnt').textContent);
}

// ---- words ----

const setText = (id, text) => { const it = byId(id); if (it.textContent !== text) it.textContent = text; };
const NUMBER = ['no', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'];
const some = n => NUMBER[n] ?? String(n);

function speak(at) {
  let said;
  const shares = forward.probabilities, best = forward.prediction, order = shares.map((_, i) => i).sort((a, b) => shares[b] - shares[a]), top = shares[best];
  if (!at.done) {
    const out = two() ? forward.layers[0].usedActivation : null;
    said = {
      weigh: ['Multiply and add', `Every ${two() ? 'hidden neuron' : 'answer'} multiplies each of the 64 numbers by a weight of its own and adds it to its sum. Cell ${Math.min(INPUTS, at.n + 1)} is next. Orange raises a sum, blue lowers it.`],
      pass: ['Keep what is above nought', two() ? `A sum below nought becomes 0, and the others stay as they are. Of the ${out.length} neurons, ${out.filter(a => a > 0).length} have something to pass on.` : ''],
      add: ['Multiply and add again', two() ? `Every answer does the same with what the hidden neurons pass on. Neuron ${Math.min(out.length, at.n + 1)} is next.` : ''],
      share: ['Turn scores into shares', 'The ten shares begin equal. As the scores come in at full strength, each point more makes a share 2.7 times larger against the others.'],
    }[at.phase];
  } else if (!cells.some(Boolean)) {
    said = ['Draw a digit', `With an empty box the network still has to give one of its ten answers. All it has are its biases, and it says ${best}.`];
  } else {
    const sure = top > 0.9 ? `It reads ${one(best)}` : top > 0.5 ? `Perhaps ${one(best)}` : 'It can’t decide';
    const truth = now.scan !== null && mode === 'read' ? scans[now.scan].digit : null;
    let why = `The ${best} gets ${percent(top)}% of the shares and the ${order[1]} comes next with ${percent(shares[order[1]])}%.`.replace('<1%', 'less than 1%').replace('>99%', 'more than 99%');
    if (truth !== null) why += truth === best ? ` The writer meant ${one(truth)}.` : ` But the writer meant ${one(truth)}.`;
    if (mode === 'learn') why += ` This is your own network, after ${learner.steps.toLocaleString('en-GB')} step${learner.steps === 1 ? '' : 's'}.`;
    else if (before) why += before.prediction === best ? ` The network as it was trained says ${best} too. The marks on the bars are its shares.` : ` As it was trained, the network says ${before.prediction}. The marks on the bars are its shares.`;
    else {
      const [right, all] = SURE[now.net][Math.min(9, Math.floor(top * 10))];
      if (all >= 20) why += ` Of the ${all} test scans that it was about this sure of, it got ${right} right.${truth === null ? ' Nobody has counted that for drawings like yours.' : ''}`;
    }
    said = [sure, why];
  }
  byId('state').setAttribute('aria-live', show || playing || learning ? 'off' : 'polite'); // a screen reader hears where it ends, and not every moment on the way
  setText('state', said[0]);
  setText('why', said[1]);
  setText('says', at.done && cells.some(Boolean) ? `${said[0]}: ${percent(top)}% of the shares` : said[0]); // near the pad on a phone, where the answers are further down
  setText('what', now.scan !== null ? 'A scan' : 'Your drawing');
}

function draw() {
  if (!ready) return;
  const end = length(model.length), at = passAt(model, forward, Math.min(clock, end));
  demo.dataset.mode = mode;
  if (mode === 'tutorial') {
    for (const button of demo.querySelectorAll('.tabs [data-mode]')) button.setAttribute('aria-pressed', button.dataset.mode === mode);
    lesson.draw();
    return;
  }
  tiles();
  if (!places) measure();
  drawPad();
  drawSeen(at);
  drawStrip(at);
  drawTiles(at);
  drawAnswers(at);
  drawLinks(at);
  drawInside(at);
  speak(at);
  if (mode === 'learn') drawCurve();
  time.value = Math.round(1000 * Math.min(1, clock / end));
  setText('go', playing ? 'Pause' : 'Play');
  for (const button of demo.querySelectorAll('.tabs [data-mode]')) button.setAttribute('aria-pressed', button.dataset.mode === mode);
  const pressed = { net: now.net, shows, speed, amount: setup.amount, neurons: setup.neurons, pace };
  for (const [key, value] of Object.entries(pressed)) for (const button of demo.querySelectorAll(`button[data-${key}]`)) button.setAttribute('aria-pressed', button.dataset[key] === String(value));
  byId('fit').checked = now.fit;
  byId('undo').disabled = !past.length;
  byId('redo').disabled = !future.length;
  byId('restore').disabled = !altered();
  const off = now.held.length, edits = now.edits.length;
  setText('changes', !off && !edits ? 'The network is as it was trained.' : `You have ${[off && `switched off ${some(off)} neuron${off > 1 ? 's' : ''}`, edits && `changed ${some(edits)} number${edits > 1 ? 's' : ''}`].filter(Boolean).join(' and ')}.`);
  setText('train', learning ? 'Pause' : learner?.steps >= ENOUGH ? 'Learn again from the start' : learner?.steps ? 'Go on learning' : 'Start learning');
  const rate = byId('rate');
  rate.value = Math.log10(setup.rate);
  rate.closest('.control').querySelector('output').value = setup.rate.toPrecision(2).replace(/0+$/, '').replace(/\.$/, '');
  byId('seed').value = `number ${setup.seed}`;
  pad.setAttribute('aria-label', now.scan !== null ? `A scan of ${one(scans[now.scan].digit)}` : now.strokes.length ? 'Your drawing' : 'An empty box to draw a digit in');
  seen.setAttribute('aria-label', `The 64 numbers, 8 rows of 8. Row ${Math.floor(cursor / 8) + 1}, column ${cursor % 8 + 1} has ${cells[cursor]} of 16. Arrow keys move, space fills or empties, plus and minus change it by one.`);
  byId('hint').hidden = !(show && !show.still) && (now.strokes.length > 0 || now.cells !== null);
}

/** The buttons of the neurons, made anew when there are more or fewer of them. */
let made = '';
function tiles() {
  const count = two() ? model[0].weights.length : 10, kind = `${two()}-${count}`;
  if (kind === made) return;
  made = kind;
  places = null;
  byId('hidden').replaceChildren(...Array.from({ length: count }, (_, row) => {
    const tile = Object.assign(document.createElement('button'), { className: 'tile', type: 'button', innerHTML: `<canvas width="8" height="8"></canvas><span class="sum"><i></i></span><span class="which">${two() ? row + 1 : row}</span>` });
    tile.dataset.row = row;
    return tile;
  }));
  byId('hidden').setAttribute('aria-label', two() ? 'The hidden neurons' : 'The map of each answer');
  byId('middle').innerHTML = two() ? `<b>${count} hidden neurons</b>, each with a map of 64 weights` : '<b>No hidden layer.</b> Each answer has a map of 64 weights';
}

// ---- time ----

let frame = 0, last = 0, checked = 0;
const still = () => matchMedia('(prefers-reduced-motion: reduce)').matches || document.documentElement.dataset.motion === 'less';
function wake() { if (!frame && !document.hidden) { last = performance.now(); frame = requestAnimationFrame(tick); } }
function tick(at) {
  frame = 0;
  const passed = Math.min(0.1, Math.max(0, (at - last) / 1000));
  last = at;
  if (show) write(passed);
  if (learning) learn(passed);
  if (playing) {
    clock += passed * speed;
    if (clock >= goal) { const end = goal >= length(model.length) - 1e-6; clock = end ? Infinity : goal; playing = false; goal = Infinity; }
    draw();
  }
  if (show || learning || playing) { last = at; frame = requestAnimationFrame(tick); }
}
function play(to = Infinity) {
  const end = length(model.length);
  if (clock >= end) clock = 0;
  goal = Math.min(to, end);
  playing = true;
  wake();
  draw();
}

/** Until somebody takes over, a pen writes one digit after another, and the network reads along. Then the digit goes through it part by part. */
const SCRIPT = [[3, 0], [8, 1], [5, 1], [2, 0], [4, 1], [9, 0], [6, 0], [0, 1], [7, 1]];
function write(passed) {
  show.t += passed;
  const [digit, way] = SCRIPT[show.i % SCRIPT.length], strokes = DIGITS[digit][way];
  if (show.t < 1.8) {
    settle();
    now = { ...PLAIN, strokes: placed(begun(strokes, Math.max(0.02, show.t / 1.6)), 0.76, 0.12, 0.04) };
    think();
  } else if (!show.through) {
    show.through = true;
    clock = 0;
    playing = true;
    goal = length(model.length);
  } else if (show.t > 1.8 + length(2) / speed + 2.5) show = { t: 0, i: show.i + 1 };
}
function takeOver() {
  if (!show) return;
  show = null;
  settle();
  think();
}
/** Somebody asked for less motion while the pen was writing by itself: a whole digit stays. */
function calm() {
  if (!show || !still()) return;
  show = null;
  settle();
  now = { ...PLAIN, strokes: DIGITS[3][0] };
  think();
}

// ---- learning ----

function newLearner() {
  learning = tooLong = false;
  learner = new DigitLearner({ scans: scans.slice(0, setup.amount), hidden: setup.neurons, seed: setup.seed });
  record = [];
  note();
}
function note() {
  const practice = learner.check(scans.slice(0, setup.amount)), unseen = learner.check(scans.slice(PRACTICE));
  record.push({ steps: learner.steps, practice: practice.right, unseen: unseen.right });
  checked = learner.steps;
}
function learn(passed) {
  owed = Math.min(pace * 0.1 + 1, owed + passed * pace);
  const due = () => checked + Math.max(1, Math.floor(checked * 0.04)); // the curve has its steps close together where it begins
  const until = performance.now() + 9;
  while (owed >= 1 && performance.now() < until) {
    try { learner.step(setup.rate); } catch (error) {
      if (!(error instanceof RangeError)) throw error;
      tooLong = true;
      break;
    }
    owed--;
    if (learner.steps >= due()) note();
  }
  if (tooLong || learner.steps >= ENOUGH) { learning = false; if (checked !== learner.steps) note(); }
  think();
}

// ---- hands ----

const place = (canvas, event) => { const r = canvas.getBoundingClientRect(); return [(event.clientX - r.left) / r.width, (event.clientY - r.top) / r.height].map(a => Math.max(0, Math.min(1, a))); };
let pen = null;
pad.addEventListener('pointerdown', event => {
  if (event.button || pen !== null) return;
  const shown = show !== null; // the digit that is there was written by the pen that writes by itself
  takeOver();
  pad.setPointerCapture(event.pointerId);
  pen = event.pointerId;
  settle();
  const fresh = shown || now.scan !== null || now.cells !== null; // so do a scan, and numbers set by hand: they make room for the pen
  set({ strokes: [...(fresh ? [] : now.strokes), [place(pad, event)]], cells: null, scan: null });
});
pad.addEventListener('pointermove', event => {
  if (pen !== event.pointerId) return;
  const points = (event.getCoalescedEvents?.() ?? []).concat(event).map(it => place(pad, it)), stroke = now.strokes.at(-1).slice();
  for (const p of points) { const [x, y] = stroke.at(-1); if (Math.hypot(p[0] - x, p[1] - y) > 0.008) stroke.push(p); }
  if (now.strokes.reduce((all, it) => all + it.length, 0) > 4000) return;
  set({ strokes: [...now.strokes.slice(0, -1), stroke] }, { undo: false });
});
for (const name of ['pointerup', 'pointercancel']) pad.addEventListener(name, event => { if (pen === event.pointerId) pen = null; });

/** Sets one of the 64 numbers by hand. */
const shade = (k, to, options) => { const next = cells.slice(); next[k] = Math.max(0, Math.min(16, to)); settle(); set({ cells: next, scan: null }, options); };
const cellAt = (canvas, event) => { const [x, y] = place(canvas, event); return Math.min(7, Math.floor(y * 8)) * 8 + Math.min(7, Math.floor(x * 8)); };
let filling = null, hand = ''; // `hand` is what pressed last: older browsers don't say it of a click
seen.addEventListener('pointerdown', event => {
  hand = event.pointerType;
  if (event.button || hand === 'touch') return; // a finger may be scrolling past: a tap is heard below
  takeOver();
  seen.setPointerCapture(event.pointerId);
  cursor = cellAt(seen, event);
  filling = cells[cursor] > 7 ? 0 : 16;
  shade(cursor, filling);
});
seen.addEventListener('pointermove', event => {
  if (filling === null) return;
  const k = cellAt(seen, event);
  if (k !== cursor || cells[k] !== filling) { cursor = k; shade(k, filling, { undo: false }); }
});
for (const name of ['pointerup', 'pointercancel']) seen.addEventListener(name, () => { filling = null; });
seen.addEventListener('click', event => {
  if (hand !== 'touch') return;
  takeOver();
  cursor = cellAt(seen, event);
  shade(cursor, cells[cursor] > 7 ? 0 : 16);
});
seen.addEventListener('keydown', event => {
  const move = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -8, ArrowDown: 8 }[event.key];
  if (event.ctrlKey || event.metaKey || event.altKey) return;
  if (move) {
    const to = cursor + move;
    if (to >= 0 && to < 64 && !(Math.abs(move) === 1 && Math.floor(to / 8) !== Math.floor(cursor / 8))) cursor = to;
    takeOver();
    draw();
  } else if (event.key === ' ' || event.key === 'Enter') { takeOver(); shade(cursor, cells[cursor] > 7 ? 0 : 16); }
  else if (event.key === '+' || event.key === '=') { takeOver(); shade(cursor, cells[cursor] + 1); }
  else if (event.key === '-') { takeOver(); shade(cursor, cells[cursor] - 1); }
  else return;
  event.preventDefault();
  event.stopPropagation();
});
for (const name of ['focus', 'blur']) seen.addEventListener(name, () => draw());

byId('clear').onclick = () => { takeOver(); settle(); set({ strokes: [], cells: null, scan: null }); };
function back(from, to) {
  takeOver();
  if (!from.length) return;
  to.push(now);
  now = from.pop();
  settle();
  think();
}
byId('undo').onclick = () => back(past, future);
byId('redo').onclick = () => back(future, past);

byId('hidden').addEventListener('click', event => {
  const tile = event.target.closest('.tile');
  if (!tile) return;
  chosen = { layer: 0, row: Number(tile.dataset.row) };
  part = Math.min(part, 63);
  draw();
});
byId('hidden').addEventListener('dblclick', event => { const tile = event.target.closest('.tile'); if (tile && two() && mode === 'read') silence(Number(tile.dataset.row)); });
byId('answers').replaceChildren(...Array.from({ length: 10 }, (_, i) => {
  const it = Object.assign(document.createElement('button'), { className: 'answer', type: 'button', innerHTML: `<b>${i}</b><span class="score"><i></i></span><span class="share"><i></i><u hidden></u></span><span class="number"></span>` });
  it.onclick = () => {
    chosen = { layer: model.length - 1, row: i };
    if (two()) part = Math.min(part, model[0].weights.length - 1);
    draw();
  };
  return it;
}));
map.addEventListener('click', event => { part = cellAt(map, event); draw(); });
byId('part').oninput = event => { part = event.target.valueAsNumber; draw(); };

function silence(row) {
  takeOver();
  settle();
  set({ held: now.held.includes(row) ? now.held.filter(j => j !== row) : [...now.held, row] });
}
byId('silence').onclick = () => silence(chosen.row);
/** A slider of a weight or a bias. One pull is one step for Undo, and pulled back to where it was, as near as the slider gets, it is no change. */
for (const id of ['weight', 'bias']) {
  const it = byId(id);
  let pulling = false;
  it.oninput = () => {
    const value = it.valueAsNumber; // before the picture is brought up to date, which sets the slider too
    takeOver();
    settle();
    const edit = [chosen.layer, chosen.row, id === 'bias' ? null : part, value], rest = now.edits.filter(other => !sameEdit(other, edit));
    const was = id === 'bias' ? plain[edit[0]].bias[edit[1]] : plain[edit[0]].weights[edit[1]][edit[2]];
    set({ edits: Math.abs(was - value) <= 0.025 ? rest : [...rest, edit] }, { undo: !pulling });
    pulling = true;
  };
  it.onchange = () => { pulling = false; };
}
byId('restore').onclick = () => { takeOver(); settle(); set({ edits: [], held: [] }); };
byId('fit').onchange = event => { const fit = event.target.checked; takeOver(); settle(); set({ fit, ...(now.scan === null && now.strokes.length ? { cells: null } : {}) }); };

// Each of these asks where the digit is before it stops the pen that writes by itself, because that sends the digit to the end.
byId('go').onclick = () => { const was = playing, at = clock; takeOver(); if (was) { playing = false; clock = at; draw(); } else play(); };
byId('next').onclick = () => {
  const at = clock;
  takeOver();
  const all = stops(model.length), from = at >= all.at(-1) ? 0 : at;
  clock = from;
  play(all.find(end => end > from + 1e-6));
};
time.oninput = () => { const to = time.valueAsNumber; takeOver(); playing = false; clock = to >= 1000 ? Infinity : to / 1000 * length(model.length); draw(); };
for (const button of demo.querySelectorAll('[data-speed]')) button.onclick = () => { speed = Number(button.dataset.speed); draw(); };
for (const button of demo.querySelectorAll('[data-shows]')) button.onclick = () => { shows = button.dataset.shows; draw(); };
for (const button of demo.querySelectorAll('button[data-net]')) button.onclick = () => { takeOver(); settle(); if (now.net !== button.dataset.net) set({ net: button.dataset.net, edits: [], held: [] }); };

function turnTo(next) {
  takeOver();
  settle();
  lesson.rest();
  mode = next;
  places = null; // the network had no place while the tutorial stood there
  learning = false;
  if (mode === 'learn') {
    if (!aside) {
      aside = { now, past, future };
      now = { ...now, held: [], edits: [] };
      past = [];
      future = [];
    }
    if (!learner) newLearner();
    if (!cells.some(Boolean)) now = { ...now, strokes: DIGITS[3][0], cells: null, scan: null };
  } else if (mode === 'read' && aside) {
    const { held, edits } = aside.now, same = ['strokes', 'cells', 'scan'].every(key => now[key] === aside.now[key]);
    past = same ? aside.past : [...aside.past, aside.now].slice(-KEPT); // another digit came along from Learn: Undo brings back the one before
    future = same ? aside.future : [];
    now = { ...now, held, edits };
    aside = null;
  }
  think();
}
for (const button of demo.querySelectorAll('.tabs [data-mode]')) button.onclick = () => { turnTo(button.dataset.mode); if (mode === 'tutorial') lesson.toTop(); };
const lesson = tutorial({ sheet, grey, signed, still, colour: () => colour, leave() { turnTo('learn'); demo.querySelector('.tabs [data-mode="learn"]').focus(); } });
byId('begin').onclick = () => { turnTo('tutorial'); lesson.go(0, 0); byId('topic').focus({ preventScroll: true }); lesson.toTop(); };
byId('train').onclick = () => {
  if (learning) { learning = false; draw(); return; }
  if (learner.steps >= ENOUGH) newLearner();
  settle();
  learning = true;
  tooLong = false;
  owed = 1;
  wake();
  draw();
};
const again = change => { const went = learning; Object.assign(setup, change); newLearner(); think(); if (went) byId('train').click(); };
byId('anew').onclick = () => { newLearner(); think(); };
byId('luck').onclick = () => again({ seed: setup.seed + 1 });
for (const button of demo.querySelectorAll('[data-amount]')) button.onclick = () => again({ amount: Number(button.dataset.amount) });
for (const button of demo.querySelectorAll('[data-neurons]')) button.onclick = () => again({ neurons: Number(button.dataset.neurons) });
for (const button of demo.querySelectorAll('[data-pace]')) button.onclick = () => { pace = Number(button.dataset.pace); draw(); };
byId('rate').oninput = event => { setup.rate = Math.min(1, 10 ** event.target.valueAsNumber); draw(); };

// ---- something to try ----

const state = it => ({ ...PLAIN, ...Object.fromEntries(['strokes', 'scan', 'fit', 'net', 'held'].filter(key => it[key] !== undefined).map(key => [key, it[key]])), ...(it.scan !== undefined ? { cells: scans[it.scan].cells } : {}) });
byId('tries').replaceChildren(...TRIES.map(it => Object.assign(document.createElement('button'), { type: 'button', textContent: it.name, onclick() {
  takeOver();
  settle();
  const next = state(it), other = next.net !== now.net;
  if (it.pick) chosen = { layer: it.pick[0], row: it.pick[1] };
  else if (other) chosen = { layer: 0, row: 0 };
  set(next);
} })));

const HELP = {
  layers: 'With it, 64 numbers go to 20 hidden neurons and from there to the ten answers. Without it, each answer weighs the 64 numbers itself. Of 1,797 scans by 13 people whom it had never met, the first got 1,717 right and the second 1,707.',
  fit: 'The scans that it learned from were all stretched to the same height and width, brought to one thickness of line, and set upright. Take this away and your drawing goes in as it stands.',
  amount: `How many scans it practises on, over and over. It is tested on ${1797 - PRACTICE} others. With few scans it soon knows them by heart and still misreads new ones.`,
  neurons: 'How many hidden neurons it has. With five it finds it hard to tell ten digits apart.',
  rate: 'How far it goes downhill at each step. With short steps it learns slowly, and with long ones it may jump about, or get stuck.',
  pace: 'How many steps it makes each second. At each it looks at 32 scans.',
  seed: 'The weights begin at random, and so does the order of the scans. The same number always gives the same run.',
  shows: 'What it looks for: its 64 weights. What it finds: each weight times the ink in that cell of your drawing.',
  part: 'One of the parts of the sum. You can also press a cell of the map.',
  weight: 'What the number that comes in is multiplied by. Pull it, and see what becomes of the answers.',
  bias: 'What the sum starts from, before anything comes in.',
  silence: 'It then passes on 0, whatever its sum is. A double click on a neuron in the picture does the same.',
};
hoverHelp(byId('panel'), byId('tip'), key => HELP[key]);

// ---- links ----

const MARKS = '0123456789abcdefg';
function link() {
  const it = new URLSearchParams();
  if (mode === 'tutorial') return new URLSearchParams({ mode, chapter: lesson.chapter + 1, step: lesson.step + 1 }).toString();
  if (mode === 'learn') {
    it.set('mode', 'learn');
    for (const [key, value] of Object.entries(setup)) it.set(key, key === 'rate' ? value.toPrecision(3) : String(value));
  }
  if (now.net !== 'mlp') it.set('net', now.net);
  if (now.scan !== null) it.set('scan', now.scan); else it.set('ink', cells.map(a => MARKS[a]).join(''));
  if (now.held.length) it.set('off', now.held.map(j => j + 1).join('.'));
  if (now.edits.length) it.set('edits', now.edits.map(([layer, row, column, value]) => [layer, row, column ?? 'b', value].join('_')).join('~'));
  it.set('neuron', `${chosen.layer}.${chosen.row}`);
  return it.toString();
}
const why = () => mode !== 'tutorial' && now.edits.length > 40 ? 'A link can’t hold so many changed numbers' : '';
/** The state in an address. What makes no sense is left out. */
function read() {
  const next = { ...PLAIN }, whole = (text, low, high) => /^\d{1,10}$/.test(text ?? '') && Number(text) >= low && Number(text) <= high ? Number(text) : null;
  if (query.get('net') === 'linear') next.net = 'linear';
  const scan = whole(query.get('scan'), 0, scans.length - 1), ink = query.get('ink');
  if (scan !== null) Object.assign(next, { scan, cells: scans[scan].cells });
  else if (/^[0-9a-g]{64}$/.test(ink ?? '')) { if (/[1-9a-g]/.test(ink)) next.cells = [...ink].map(mark => MARKS.indexOf(mark)); } else return false;
  const its = trained[next.net];
  if (its.length === 2) next.held = [...new Set((query.get('off') ?? '').split('.').map(a => whole(a, 1, 20)).filter(a => a !== null).map(a => a - 1))];
  for (const text of (query.get('edits') ?? '').split('~')) {
    const [layer, row, column, value] = text.split('_'), at = [whole(layer, 0, its.length - 1), whole(row, 0, 19), column === 'b' ? null : whole(column, 0, 63), Number(value)];
    const line = its[at[0]]?.weights[at[1]];
    if (!line || (column !== 'b' && (at[2] === null || at[2] >= line.length)) || !value || !(Math.abs(at[3]) <= 20)) continue;
    next.edits = [...next.edits.filter(other => !sameEdit(other, at)), at];
  }
  now = next;
  const [layer, row] = (query.get('neuron') ?? '').split('.').map(a => whole(a, 0, 19));
  if (layer != null && row != null && its[layer]?.weights[row]) chosen = { layer, row };
  if (query.get('mode') === 'learn') {
    const pick = (key, all) => all.includes(Number(query.get(key))) ? Number(query.get(key)) : setup[key], rate = Number(query.get('rate'));
    setup = { amount: pick('amount', [50, 200, 1000]), neurons: pick('neurons', [5, 10, 20]), rate: rate >= 0.01 && rate <= 1 ? rate : setup.rate, seed: whole(query.get('seed'), 0, 4294967295) ?? setup.seed };
    mode = 'learn';
    now = { ...now, held: [], edits: [] };
    newLearner();
  }
  return true;
}

// ---- begin ----

paints();
new MutationObserver(() => { calm(); paints(); draw(); }).observe(document.documentElement, { attributes: true });
matchMedia('(prefers-reduced-motion: reduce)').addEventListener('change', calm);
// Until the numbers are here there is nothing to press. A press that reached a button before that would find no network.
for (const name of ['click', 'dblclick', 'pointerdown', 'keydown', 'input', 'change']) demo.addEventListener(name, event => { if (!ready) event.stopPropagation(); }, true);
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { paints(); draw(); });
document.addEventListener('visibilitychange', () => { if (document.hidden) { cancelAnimationFrame(frame); frame = 0; } else if (show || learning || playing) wake(); });
new ResizeObserver(() => { places = null; draw(); }).observe(links.parentElement);
new ResizeObserver(() => draw()).observe(byId('panel'));

Promise.all([file('mlp.tsv'), file('linear.tsv'), file('scans.txt')]).then(([mlp, linear, all]) => {
  trained = { mlp: parseDigitModel(mlp), linear: parseDigitModel(linear) };
  scans = readScans(all);
  lesson.begin(scans, PRACTICE);
  ready = true;
  if (query.get('mode') === 'tutorial') {
    mode = 'tutorial';
    now = { ...PLAIN, strokes: DIGITS[3][0] };
    lesson.go(Number(query.get('step') ?? 1) - 1, Number(query.get('chapter') ?? 1) - 1);
  } else if (!read()) {
    if (still()) now = { ...PLAIN, strokes: DIGITS[3][0] };
    else show = { t: 0, i: 0 };
  }
  think();
  if (show) wake();
  // A hand anywhere on the settings stops the pen that writes by itself. Those on the picture do so where they are heard.
  byId('panel').addEventListener('pointerdown', takeOver);
  dispatchEvent(new CustomEvent('lab-ready', { detail: { link, why } }));
}).catch(error => {
  setText('state', 'The network didn’t load');
  setText('why', 'Its numbers didn’t arrive. Load the page again to have another try.');
  console.error(error);
});
