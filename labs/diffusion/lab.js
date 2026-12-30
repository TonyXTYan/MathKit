import { periodicDiffusion, diffusionGain, eulerDiffusion, exactDiffusion } from '../../js/numerical-analysis/index.js';

const byId = id => document.getElementById(id);
const svg = document.querySelector('.stage svg');
const sheet = svg.querySelector('.draw');
const inputs = ['cells', 'percent', 'steps'].map(byId);
const [cells, percent, steps] = inputs;
const last = Number(steps.max);
const query = new URLSearchParams(location.search);
const still = matchMedia('(prefers-reduced-motion: reduce)');

// Temperatures start between 0 and 1. A drawing by hand has the shape "drawn".
const shapes = {
  spot: (j, n) => Number(Math.abs(j - Math.floor(n / 2)) <= Math.floor(n / 10)),
  half: (j, n) => Number(j >= Math.floor(n / 4) && j < Math.floor(n / 4) + Math.floor(n / 2)),
  wave: (j, n) => 0.5 + 0.5 * Math.cos(2 * Math.PI * (j * Math.floor(n / 2) % n) / n),
};
let shape = Object.hasOwn(shapes, query.get('shape') ?? '') ? query.get('shape') : 'spot';
let start, grid, size, timer = 0;

const link = () => new URLSearchParams([...inputs.map(input => [input.id, input.value]), ['shape', shape]]).toString();
const why = () => shape === 'drawn' ? 'A link can’t hold a start drawn by hand' : '';

function ring() {
  const n = cells.valueAsNumber;
  if (shape !== 'drawn') start = Array.from({ length: n }, (_, j) => shapes[shape](j, n));
  else if (start.length !== n) start = Array.from({ length: n }, (_, j) => start[Math.floor((j + 0.5) / n * start.length)]);
  grid = periodicDiffusion([n], [1], 1);
}

function measure() {
  const width = Math.max(280, svg.clientWidth), small = width < 520;
  const left = 48, right = width - 16;
  const top = 38, bottom = top + (small ? 190 : 235), gainTop = bottom + 62, gainBottom = gainTop + (small ? 105 : 120);
  size = { width, height: gainBottom + 44, left, right, top, bottom, gainTop, gainBottom };
  svg.setAttribute('viewBox', `0 0 ${width} ${size.height}`);
  Object.entries({ x: left, y: top, width: right - left, height: bottom - top }).forEach(it => sheet.setAttribute(...it));
}

const number = value => {
  const text = Math.abs(value) >= 1000 ? value.toExponential(1).replace('e+', ' × 10^') : value.toFixed(2);
  return (text === '-0.00' ? '0.00' : text).replace('-', '−');
};

/** The axis of the temperatures: 0 to 1 with a margin until a value leaves it, and then as far as it needs. */
function axis(values) {
  const far = Math.max(...values.map(a => Math.abs(a - 0.5)));
  const half = far <= 0.5001 ? 0.62 : far * 1.12;
  const reach = Math.max(half - 0.5, 0);
  const tick = half < 1 ? 0.5 : 10 ** Math.floor(Math.log10(half)) * (half / 10 ** Math.floor(Math.log10(half)) > 5 ? 5 : half / 10 ** Math.floor(Math.log10(half)) > 2 ? 2 : 1);
  const [low, high] = [-reach, 1 + reach], marks = [];
  for (let a = Math.ceil(low / tick) * tick; a <= high; a += tick) marks.push(a);
  return { low, high, marks };
}

function scene(now, exact, dt) {
  const { width, height, left, right, top, bottom, gainTop, gainBottom } = size;
  const n = now.length, pitch = (right - left) / n;
  const { low, high, marks } = axis([...now, ...start]);
  const Y = a => bottom - (a - low) * (bottom - top) / (high - low);
  const bars = now.map((a, j) => {
    const from = Math.min(Y(0), Y(a)), tall = Math.max(Math.abs(Y(a) - Y(0)), 1);
    return `<rect x="${left + j * pitch + 1}" y="${from}" width="${Math.max(pitch - 2, 1)}" height="${tall}" fill="var(--${a < -1e-9 ? 'wave' : 'mark'})" opacity=".85"/>`;
  }).join('');
  const steps = values => values.map((a, j) => `${j ? 'L' : 'M'}${left + j * pitch} ${Y(a)} H${left + (j + 1) * pitch}`).join(' ');

  // The gains run from 1 down to −1.4, which is as far as the slider goes.
  const top2 = Math.floor(n / 2);
  const X = k => left + 14 + k * (right - left - 28) / top2;
  const G = g => gainBottom - (g + 1.5) * (gainBottom - gainTop) / 2.7;
  const gains = Array.from({ length: top2 + 1 }, (_, k) => diffusionGain(grid.rate([k]), dt));
  const beyond = percent.valueAsNumber > 100;
  const dots = gains.map((g, k) => {
    const grows = beyond && g < -1;
    return `<circle cx="${X(k)}" cy="${G(g)}" r="${grows ? 6 : 4}" fill="var(--${grows ? 'mark' : 'wave'})"/>`;
  }).join('');
  const names = [...new Set([0, Math.round(top2 / 2), top2])];
  byId('scene').innerHTML = `
    <text x="${left}" y="24">Temperature</text>
    <text x="${right}" y="24" text-anchor="end">Dashed: exact in time</text>
    ${marks.map(a => `<path d="M${left} ${Y(a)} H${right}" stroke="var(--${Math.abs(a) < 1e-12 ? 'edge' : 'line'})"/>
      <text x="${left - 8}" y="${Y(a) + 5}" text-anchor="end">${(Math.abs(a) >= 1000 ? a.toExponential(0).replace('e+', 'e') : String(Number(a.toPrecision(3)))).replace('-', '−')}</text>`).join('')}
    ${bars}
    <path d="${steps(exact)}" fill="none" stroke="var(--ink)" stroke-width="1.6" stroke-dasharray="5 4"/>
    <text x="${(left + right) / 2}" y="${bottom + 20}" text-anchor="middle">Place round the ring</text>
    <text x="${left}" y="${gainTop - 10}">Gain of each wave in one step</text>
    <rect x="${left}" y="${G(1)}" width="${right - left}" height="${G(-1) - G(1)}" fill="var(--wave)" opacity=".13"/>
    <path d="M${left} ${G(1)} H${right} M${left} ${G(-1)} H${right}" stroke="var(--wave)" stroke-width="2" stroke-dasharray="7 5"/>
    <path d="M${left} ${G(0)} H${right}" stroke="var(--edge)"/>
    ${[1, 0, -1].map(g => `<text x="${left - 8}" y="${G(g) + 5}" text-anchor="end">${String(g).replace('-', '−')}</text>`).join('')}
    <text x="${left + 8}" y="${G(-1) + 17}">Below −1: grows</text>
    <polyline points="${gains.map((g, k) => X(k) + ',' + G(g)).join(' ')}" fill="none" stroke="var(--soft)"/>
    ${dots}
    ${names.map(k => `<text x="${X(k)}" y="${gainBottom + 17}" text-anchor="middle">${k}</text>`).join('')}
    <text x="${(left + right) / 2}" y="${height - 6}" text-anchor="middle">Waves round the ring</text>`;
}

/** The largest part of the start in a wave that grows. Without one, only rounding can set the growth off. */
function seed() {
  const n = start.length, dt = percent.valueAsNumber / 100 * grid.maxStep;
  let most = 0;
  for (let k = 1; k <= n / 2; k++) {
    if (diffusionGain(grid.rate([k]), dt) >= -1) continue;
    const part = turn => start.reduce((sum, a, j) => sum + a * turn(2 * Math.PI * (j * k % n) / n), 0) / n;
    most = Math.max(most, Math.hypot(part(Math.cos), part(Math.sin)));
  }
  return most;
}

function verdict(now) {
  const p = percent.valueAsNumber;
  if (p > 100) {
    if (seed() < 1e-9) return ['This start hides it', 'The step is too long, but the waves that would grow are missing from this start. Only rounding could set them off. Change one cell and they appear.'];
    const text = 'Heat should only spread. Here the shortest wave flips and grows at every step, until neighbours take turns to be hot and cold.';
    return Math.min(...now) < Math.min(...start) - 0.005 || Math.max(...now) > Math.max(...start) + 0.005 ?
      ['It has gone wrong', text + ' Some cells are now hotter or colder than any at the start.'] : ['It will go wrong', text];
  }
  if (p === 100) return ['On the limit', 'The shortest wave flips at every step and never shrinks. The rest smooths out and leaves it behind.'];
  return ['It smooths out', 'The mean stays and every wave shrinks. ' + (p > 50 ? 'The shortest one flips as it does, so neighbours can take turns for a while.' :
    p === 50 ? 'The shortest one is gone after a single step.' : 'None of them flips, just as in real heat flow.')];
}

function draw() {
  const count = steps.valueAsNumber, dt = percent.valueAsNumber / 100 * grid.maxStep;
  const now = eulerDiffusion(start, 1, 1, dt, count), exact = exactDiffusion(start, 1, 1, count * dt);
  scene(now, exact, dt);
  cells.parentElement.querySelector('output').value = cells.value;
  percent.parentElement.querySelector('output').value = percent.value + '%';
  steps.parentElement.querySelector('output').value = `${count}, ${(count * dt).toFixed(1)} s`;
  byId('limit').textContent = grid.maxStep.toFixed(4);
  byId('dt').textContent = dt.toFixed(4);
  byId('hot').textContent = number(Math.max(...now));
  byId('cold').textContent = number(Math.min(...now));
  byId('mean').textContent = number(now.reduce((sum, a) => sum + a, 0) / now.length);
  const [heading, words] = verdict(now);
  if (byId('state').textContent !== heading) byId('state').textContent = heading;
  byId('why').textContent = words;
  byId('next').disabled = count >= last;
  byId('play').textContent = timer ? 'Pause' : count >= last ? 'Again' : 'Play';
  for (const button of document.querySelectorAll('[data-shape]')) button.setAttribute('aria-pressed', button.dataset.shape === shape);
  for (const button of document.querySelectorAll('[data-percent]')) button.setAttribute('aria-pressed', button.dataset.percent === percent.value);
}

function pause() {
  clearInterval(timer);
  timer = 0;
}
function play() {
  pause();
  if (steps.valueAsNumber >= last) steps.value = 0;
  timer = setInterval(() => {
    steps.stepUp();
    if (steps.valueAsNumber >= last) pause();
    draw();
  }, 130);
  draw();
}
function restart() {
  pause();
  steps.value = 0;
  ring();
  draw();
}

for (const input of inputs) {
  if (query.has(input.id)) input.value = query.get(input.id);
  input.oninput = input === steps ? () => { pause(); draw(); } : restart;
}
for (const button of document.querySelectorAll('[data-percent]')) {
  button.onclick = () => { percent.value = button.dataset.percent; restart(); if (!still.matches) play(); };
}
for (const button of document.querySelectorAll('[data-shape]')) {
  button.onclick = () => { shape = button.dataset.shape; restart(); };
}
byId('play').onclick = () => {
  if (timer) { pause(); draw(); } else play();
};
byId('next').onclick = () => { pause(); steps.stepUp(); draw(); };

// A drag across the upper plot draws the start. The cells between two events of the pointer are filled in, so a quick stroke leaves no gaps.
let pen = null;
function stroke(event) {
  const box = sheet.getBoundingClientRect(), n = start.length;
  const at = Math.min(n - 1, Math.max(0, Math.floor((event.clientX - box.left) / box.width * n)));
  // At step 0 the plot runs from −0.12 to 1.12.
  const value = Math.min(1, Math.max(0, 1.12 - (event.clientY - box.top) / box.height * 1.24));
  const from = pen.at ?? at, first = pen.value ?? value;
  for (let j = Math.min(from, at); j <= Math.max(from, at); j++) start[j] = at === from ? value : first + (value - first) * (j - from) / (at - from);
  Object.assign(pen, { at, value });
  draw();
}
sheet.addEventListener('pointerdown', event => {
  if (event.button || pen) return;
  pen = { id: event.pointerId };
  sheet.setPointerCapture(event.pointerId);
  shape = 'drawn';
  restart();
  stroke(event);
});
sheet.addEventListener('pointermove', event => { if (pen?.id === event.pointerId) stroke(event); });
for (const name of ['pointerup', 'pointercancel']) sheet.addEventListener(name, event => { if (pen?.id === event.pointerId) pen = null; });

ring();
new ResizeObserver(() => { measure(); draw(); }).observe(svg.parentElement);
measure();
draw();
dispatchEvent(new CustomEvent('lab-ready', { detail: { link, why } }));
