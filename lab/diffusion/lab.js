import { periodicDiffusion, eulerDiffusion } from '../../js/numerical-analysis/index.js?v=dd2647f07f';

const byId = id => document.getElementById(id);
const demo = document.querySelector('.demo');
const [sheet, plot, percent] = ['sheet', 'gain', 'percent'].map(byId);
const query = new URLSearchParams(location.search);

// Cells are 1 m wide and the diffusivity is 1 m²/s. The longest stable step is then 0.25 s on both sheets.
const sizes = { paint: [60, 96], puzzle: [10, 16] };
const limits = Object.fromEntries(Object.entries(sizes).map(([name, shape]) => [name, periodicDiffusion(shape, [1, 1], 1).maxStep]));
const lengths = [0.6, 1, 3, 9]; // of the puzzle's steps, against the limit
const goal = 0.1, fewest = 12, plain = 32; // tests/numerical-analysis/diffusion.test.mjs has both counts
const giveUp = 1e12;

let mode = query.get('mode') === 'puzzle' ? 'puzzle' : 'paint';
let field, start, moves = [], frame = 0, before = 0, brush = 1, pen = null, painted = false, broke = false, best = null;
try { best = Number(localStorage.getItem('mathkit-even')) || null; } catch { /* a page without storage keeps no records */ }

const link = () => new URLSearchParams(mode === 'puzzle' ? { mode } : { percent: percent.value }).toString();
const why = () => mode === 'paint' && painted ? 'A link can’t hold a picture painted by hand' : '';
const reach = () => field.reduce((most, a) => Math.max(most, Math.abs(a)), 0);
const step = (now, length, count = 1) => eulerDiffusion(now, sizes[mode], [1, 1], 1, length * limits[mode], count);

/** The first picture: the words HOT and COLD, one of each. */
function words() {
  const [rows, columns] = sizes.paint, c = Object.assign(document.createElement('canvas'), { width: columns, height: rows }).getContext('2d', { willReadFrequently: true });
  c.textAlign = 'center';
  c.textBaseline = 'middle';
  c.font = '900 29px Arial, Helvetica, sans-serif';
  c.fillStyle = '#f00';
  c.fillText('HOT', columns / 2, rows * 0.29);
  c.fillStyle = '#00f';
  c.fillText('COLD', columns / 2, rows * 0.76);
  const { data } = c.getImageData(0, 0, columns, rows);
  return Float64Array.from({ length: rows * columns }, (_, at) => (data[4 * at] - data[4 * at + 2]) / 255 * data[4 * at + 3] / 255);
}
const block = () => Float64Array.from({ length: 160 }, (_, at) => Number(at % 16 >= 3 && at % 16 < 8 && Math.floor(at / 16) >= 2 && Math.floor(at / 16) < 7));
const mean = 25 / 160;
const uneven = () => field.reduce((most, a) => Math.max(most, Math.abs(a - mean)), 0);

let scale, colour;
function paints() {
  const style = getComputedStyle(demo), read = name => style.getPropertyValue('--' + name).trim();
  colour = Object.fromEntries(['band', 'hot', 'cold', 'ink', 'text', 'soft', 'line', 'edge', 'well', 'accent', 'sans'].map(name => [name, read(name)]));
  // 511 colours from as cold as the start allows, through the ground of the picture, to as hot.
  const c = Object.assign(document.createElement('canvas'), { width: 511, height: 1 }).getContext('2d', { willReadFrequently: true });
  const ramp = c.createLinearGradient(0, 0, 511, 0);
  [read('low1'), colour.cold, read('low0'), colour.well, read('high0'), colour.hot, read('high1')].forEach((it, i) => ramp.addColorStop([0, 0.2, 0.38, 0.5, 0.62, 0.8, 1][i], it));
  c.fillStyle = ramp;
  c.fillRect(0, 0, 511, 1);
  scale = c.getImageData(0, 0, 511, 1).data;
}

function drawSheet() {
  const [rows, columns] = sizes[mode];
  // In the puzzle a cell is drawn large, with a line between neighbours.
  const size = mode === 'puzzle' ? 24 : 1;
  if (sheet.width !== columns * size || sheet.height !== rows * size) Object.assign(sheet, { width: columns * size, height: rows * size });
  sheet.style.aspectRatio = `${columns} / ${rows}`;
  const c = sheet.getContext('2d'), image = c.createImageData(columns * size, rows * size);
  for (let y = 0; y < rows * size; y++) for (let x = 0; x < columns * size; x++) {
    const a = field[Math.floor(y / size) * columns + Math.floor(x / size)];
    const from = 4 * Math.max(0, Math.min(510, Math.round(255 + 255 * a))), at = 4 * (y * columns * size + x);
    const gap = size > 1 && (x % size === 0 || y % size === 0);
    for (let i = 0; i < 3; i++) image.data[at + i] = scale[from + i] * (gap ? 0.82 : 1);
    image.data[at + 3] = 255;
  }
  c.putImageData(image, 0, 0);
}

/** What the steps do to each wave, from the broadest on the left to the checkerboard on the right. */
function drawPlot() {
  const width = Math.max(200, plot.parentElement.clientWidth), height = 210, ratio = Math.min(3, devicePixelRatio || 1);
  plot.width = Math.round(width * ratio);
  plot.height = Math.round(height * ratio);
  plot.style.height = height + 'px';
  const c = plot.getContext('2d');
  c.scale(ratio, ratio);
  c.font = `14px ${colour.sans}`;
  const left = 46, right = width - 14, top = 34, bottom = height - 30, X = s => left + s * (right - left);
  const paint = mode === 'paint', p = percent.valueAsNumber / 100;
  // The puzzle's plot has powers of ten, since a few long steps make a wave thousands of times larger.
  const low = paint ? -1.7 : -3, high = paint ? 1.15 : 4;
  const Y = a => bottom - (a - low) / (high - low) * (bottom - top);
  const value = paint ? s => 1 - 2 * p * s : s => Math.log10(Math.max(1e-9, Math.abs(moves.reduce((a, m) => a * (1 - 2 * m * s), 1))));
  c.fillStyle = colour.text;
  c.fillText(paint ? 'What one step does to each wave' : `What your ${moves.length || ''} step${moves.length === 1 ? '' : 's'} did to each wave`.replace('  ', ' '), 8, 20);
  c.save();
  c.beginPath();
  c.rect(left, top, right - left, bottom - top);
  c.clip();
  c.globalAlpha = 0.14;
  c.fillStyle = colour.band;
  c.fillRect(left, Y(paint ? 1 : 0), right - left, paint ? Y(-1) - Y(1) : bottom - Y(0));
  c.globalAlpha = 1;
  c.strokeStyle = colour.band;
  c.lineWidth = 1.5;
  c.setLineDash([7, 5]);
  c.beginPath();
  for (const a of paint ? [1, -1] : [0]) { c.moveTo(left, Y(a)); c.lineTo(right, Y(a)); }
  c.stroke();
  c.setLineDash([]);
  c.lineWidth = 3;
  // The curve is drawn once in the colour of waves that shrink, and again in the other where they grow.
  for (const grows of [false, true]) {
    c.strokeStyle = grows ? colour.hot : colour.band;
    c.beginPath();
    let on = false;
    for (let i = 0; i <= 400; i++) {
      const a = value(i / 400), here = (paint ? a < -1.0001 : a > 0.0001) === grows;
      if (here) on ? c.lineTo(X(i / 400), Y(a)) : c.moveTo(X(i / 400), Y(a));
      on = here;
    }
    c.stroke();
  }
  c.restore();
  c.fillStyle = colour.soft;
  c.textAlign = 'right';
  for (const [a, name] of paint ? [[1, '1'], [0, '0'], [-1, '−1']] : [[4, '10⁴'], [2, '100'], [0, '1'], [-2, '0.01']]) c.fillText(name, left - 8, Y(a) + 5);
  c.fillText('checkerboard', right, height - 9);
  c.textAlign = 'left';
  c.fillText('broad', left, height - 9);
}

const setText = (id, text) => { if (byId(id).textContent !== text) byId(id).textContent = text; };
const number = a => a >= 1e4 ? '10' + String(Math.floor(Math.log10(a))).replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]) : a >= 100 ? a.toFixed(0) : a.toFixed(2);

function speak() {
  const p = percent.valueAsNumber;
  let said;
  if (mode === 'puzzle') {
    const off = uneven(), n = moves.length;
    if (off <= goal) said = [`Even in ${n} step${n === 1 ? '' : 's'}`, (n === fewest ? 'Nobody can do it in fewer with these steps. ' : n < plain ? `That beats ${plain} steps at the limit. The fewest possible is ${fewest}. ` : `Steps at the limit take ${plain}. Try some long ones. `) +
      'A long step evens out the broad waves and blows up the fine ones, and short steps wipe those out. The order makes no difference.'];
    else if (reach() > 1.05) said = ['The fine pattern has blown up', `Some cell is ${number(off)} from the mean. A short step wipes out the checkerboard, and the long step’s work on the broad waves stays.`];
    else said = [n ? `${n} step${n === 1 ? '' : 's'} taken` : 'Even it out', `The worst cell is ${off.toFixed(2)} from the mean, and it has to get to ${goal.toFixed(1)}.` + (best ? ` Your best is ${best} steps.` : '')];
  } else {
    const most = reach();
    if (most > 1.3 && p > 100) broke = true;
    if (most > 1.3) said = p > 100 ? ['It breaks up', `Each cell trades with its neighbours, and a step this long trades too much. They overshoot, and trade back even more. The largest value is ${number(most)}. Now drop the step to half.`] :
      ['It heals', 'With shorter steps the checkerboard shrinks faster than anything else.'];
    else if (p > 100) said = ['Too long a step', 'The finest pattern now grows at every step. It starts too small to see, wherever the picture has sharp edges.'];
    else if (broke) said = ['Saved', 'The heat was there all along, under the checkerboard. Every wave lives its own life, so wiping out one leaves the rest as they were.'];
    else said = ['Heat spreads', p === 100 ? 'This is the longest step that works. The checkerboard flips at every step and never fades.' : 'Hot cells give to their cold neighbours until nothing is left to see. Fine details go first.'];
  }
  setText('state', said[0]);
  setText('why', said[1]);
}

function draw() {
  drawSheet();
  drawPlot();
  speak();
  const puzzle = mode === 'puzzle';
  demo.classList.toggle('puzzle', puzzle);
  byId('paint').setAttribute('aria-pressed', !puzzle);
  byId('puzzle').setAttribute('aria-pressed', puzzle);
  sheet.setAttribute('aria-label', puzzle ? 'A sheet of 16 by 10 cells with a hot block, coloured by temperature' : 'A sheet of heat to paint on, coloured by temperature');
  plot.setAttribute('aria-label', puzzle ? 'How many times larger or smaller your steps made each wave, from broad waves to the checkerboard' : 'The gain of each wave in one step, from broad waves to the checkerboard, with a band from −1 to 1');
  setText('reads', puzzle ? 'Below the dashed line a wave has shrunk. Each dip is a wave that one of your lengths wipes out.' : 'In the band a wave fades. Below −1 it flips and grows, and the checkerboard goes first.');
  percent.parentElement.querySelector('output').value = percent.value + '%';
  setText('play', frame ? 'Pause' : 'Play');
  byId('hot').setAttribute('aria-pressed', brush > 0);
  byId('cold').setAttribute('aria-pressed', brush < 0);
  byId('undo').disabled = !moves.length;
  for (const button of byId('moves').children) button.disabled = puzzle && uneven() <= goal;
}

function halt() {
  cancelAnimationFrame(frame);
  frame = 0;
}
// Two steps at a time, 30 times a second. A wave that flips at every step is then drawn the same way up each time, so nothing flickers.
function loop(now) {
  frame = requestAnimationFrame(loop);
  if (now - before < 31) return;
  before = now;
  if (pen) dab(pen.x, pen.y);
  field = step(field, percent.valueAsNumber / 100, 2);
  if (reach() > giveUp) halt(); // rounding would soon eat the picture underneath
  draw();
}
function run() {
  halt();
  frame = requestAnimationFrame(loop);
  draw();
}

/** Heat or cool a round patch, softly at its rim. */
function dab(x, y, size = 3.4, to = brush) {
  const [rows, columns] = sizes.paint, far = Math.ceil(size);
  for (let j = -far; j <= far; j++) for (let i = -far; i <= far; i++) {
    const cover = Math.max(0, Math.min(1, size - Math.hypot(i, j)));
    const at = (Math.floor(y) + j + rows) % rows * columns + (Math.floor(x) + i + columns) % columns;
    field[at] += cover * (to - field[at]);
  }
  painted = true;
}

function choose(next) {
  halt();
  mode = next;
  moves = [];
  pen = null;
  painted = broke = false;
  start = mode === 'puzzle' ? block() : words();
  field = start.slice();
  draw();
}

const place = event => {
  const box = sheet.getBoundingClientRect(), [rows, columns] = sizes.paint, inside = (a, n) => Math.max(0, Math.min(n - 1, a * n));
  return { x: inside((event.clientX - box.left) / box.width, columns), y: inside((event.clientY - box.top) / box.height, rows) };
};
sheet.addEventListener('pointerdown', event => {
  if (event.button || pen || mode === 'puzzle') return;
  sheet.setPointerCapture(event.pointerId);
  pen = { id: event.pointerId, ...place(event) };
  dab(pen.x, pen.y);
  if (frame) draw(); else run();
});
sheet.addEventListener('pointermove', event => {
  if (pen?.id !== event.pointerId) return;
  // Fill in between two events, so that a quick stroke leaves no gaps.
  const to = place(event), pieces = Math.ceil(Math.hypot(to.x - pen.x, to.y - pen.y) / 1.5);
  for (let i = 1; i <= pieces; i++) dab(pen.x + (to.x - pen.x) * i / pieces, pen.y + (to.y - pen.y) * i / pieces);
  Object.assign(pen, to);
});
for (const name of ['pointerup', 'pointercancel']) sheet.addEventListener(name, event => { if (pen?.id === event.pointerId) pen = null; });

byId('play').onclick = () => { if (frame) { halt(); draw(); } else { if (reach() > giveUp && percent.valueAsNumber > 100) percent.value = 50; run(); } };
for (const [id, to] of [['hot', 1], ['cold', -1]]) byId(id).onclick = () => { brush = to; draw(); };
byId('splash').onclick = () => {
  const [rows, columns] = sizes.paint;
  for (let i = 0; i < 7; i++) dab(Math.random() * columns, Math.random() * rows, 2 + 5 * Math.random(), i % 2 ? 1 : -1);
  if (frame) draw(); else run();
};
byId('again').onclick = () => choose('paint');
percent.oninput = draw;
for (const button of document.querySelectorAll('[data-percent]')) button.onclick = () => { percent.value = button.dataset.percent; if (frame) draw(); else run(); };

for (const length of lengths) {
  const button = Object.assign(document.createElement('button'), { textContent: length === 1 ? 'The limit' : `${length} × limit` });
  button.onclick = () => {
    if (uneven() <= goal) return;
    moves.push(length);
    field = step(field, length);
    if (uneven() <= goal && !(best <= moves.length && best)) {
      best = moves.length;
      try { localStorage.setItem('mathkit-even', best); } catch { /* no storage */ }
    }
    draw();
  };
  byId('moves').append(button);
}
byId('undo').onclick = () => {
  moves.pop();
  field = moves.reduce((now, length) => step(now, length), start.slice()); // from the start again, so that no rounding is left behind
  draw();
};
byId('retry').onclick = () => choose('puzzle');
byId('paint').onclick = () => choose('paint');
byId('puzzle').onclick = () => choose('puzzle');

if (query.has('percent')) percent.value = query.get('percent');
paints();
new MutationObserver(() => { paints(); draw(); }).observe(document.documentElement, { attributes: true });
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { paints(); draw(); });
document.addEventListener('visibilitychange', () => { if (document.hidden && frame) { halt(); draw(); } });
choose(mode);
new ResizeObserver(drawPlot).observe(plot.parentElement);
dispatchEvent(new CustomEvent('lab-ready', { detail: { link, why } }));
