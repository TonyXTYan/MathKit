import { settings, scan, extent, detectors, inView } from './scan.js';
import { drawings } from './draw.js';

const $ = id => document.getElementById(id);
const position = (x, n) => Math.min(n - 1, Math.max(0, Math.floor(x * n)));
const signed = v => (v < 0 ? '−' : v > 0 ? '+' : '') + Math.abs(v).toFixed(3);
const make = (width, height) => Object.assign(document.createElement('canvas'), { width, height });
const reduced = matchMedia('(prefers-reduced-motion: reduce)');
const model = settings(new URLSearchParams(location.search));
const link = () => new URLSearchParams(model).toString();
let data, draw, frame, last, pending;

function surface(id) {
  const canvas = $(id), { width, height } = canvas.getBoundingClientRect(), ratio = Math.min(2, window.devicePixelRatio || 1);
  canvas.width = Math.max(1, Math.round(width * ratio));
  canvas.height = Math.max(1, Math.round(height * ratio));
  const c = canvas.getContext('2d');
  c.scale(ratio, ratio);
  return [c, width, height];
}
function trace() {
  const { angle, detector, shown } = model;
  const theta = (data.angles[angle] * 180 / Math.PI).toFixed(1) + '°', t = data.detectors[detector];
  const value = signed(data.projections[angle][detector]);
  $('selected').value = angle; $('detector').value = detector;
  $('direction').textContent = $('selected-out').value = theta;
  $('detector-out').value = signed(t);
  $('selected').setAttribute('aria-valuetext', theta);
  $('detector').setAttribute('aria-valuetext', signed(t));
  $('integral').textContent = $('reading').value = value;
  $('outside').hidden = inView(data.angles[angle], t);
  const [c, w] = surface('phantom');
  draw.object(c, w, angle, detector);
  draw.sinogram(...surface('sinogram'), angle, detector, shown);
  draw.profile(...surface('profile'), angle, detector);
}
function render() {
  trace();
  const [c, w] = surface('reconstruction');
  draw.reconstruction(c, w, model.shown);
  $('progress').textContent = model.shown + ' of ' + model.angles;
  $('complete').disabled = model.shown === model.angles;
}
function build() {
  const { angles, span, filter } = model;
  $('angles').value = $('angles-out').value = angles;
  $('coverage').value = span; $('coverage-out').value = span + '°';
  $('coverage').setAttribute('aria-valuetext', span + '°');
  $('span-label').textContent = '0° to ' + span + '°';
  $('selected').max = angles - 1; $('filter').value = filter;
  $('effect').textContent = span < 180 ? 'Some directions are missing. Try adding more views over the same range. Which streaks remain?'
    : angles <= 20 ? 'A few views leave spokes between the discs. Increase the number of projections to fill the gaps.'
    : filter === 'hann' ? 'The Hann window softens high frequencies. Compare the rims of the discs with the ramp filter.'
    : 'How many views do you need to separate the two blue discs? Play the scan or add one view at a time.';
  data = scan(model);
  draw = drawings(data, make);
  render();
}
// Coalesce slider events. Moving a ray only redraws the three panels that refer to it.
function change(values) {
  const next = values.angles ?? model.angles;
  model.angle = position((model.angle + .5) / model.angles, next);
  Object.assign(model, values, { shown: next });
  pause();
  if (!pending) pending = requestAnimationFrame(() => { pending = null; build(); });
}
// A keyboard or pointer action can land before a queued slider update has painted.
function flush() {
  if (!pending) return;
  cancelAnimationFrame(pending);
  pending = null;
  build();
}
function pause() {
  if (frame) cancelAnimationFrame(frame);
  frame = null;
  $('play').textContent = model.shown === model.angles ? 'Play scan' : 'Continue';
}
function advance() {
  flush();
  model.shown = model.shown % model.angles + 1;
  model.angle = model.shown - 1;
  render();
}
function tick(now) {
  if (now - last >= Math.max(60, 4800 / model.angles)) { advance(); last = now; }
  if (model.shown === model.angles) pause();
  else frame = requestAnimationFrame(tick);
}
function select(angle, detector) {
  flush();
  pause();
  model.angle = Math.min(angle, model.angles - 1); model.detector = detector;
  trace();
}
$('selected').oninput = e => select(e.target.valueAsNumber, model.detector);
$('detector').oninput = e => select(model.angle, e.target.valueAsNumber);
$('angles').oninput = e => change({ angles: e.target.valueAsNumber });
$('coverage').oninput = e => change({ span: e.target.valueAsNumber });
$('filter').onchange = e => change({ filter: e.target.value });
$('limited').onclick = () => change({ span: 90, angles: 48 });
$('sparse').onclick = () => change({ span: 180, angles: 12 });
$('again').onclick = () => change(settings(new URLSearchParams()));
$('complete').onclick = () => { flush(); model.shown = model.angles; pause(); render(); };
$('step').onclick = () => { advance(); pause(); };
$('play').onclick = () => {
  if (frame) return pause();
  advance();
  if (model.shown === model.angles) return pause();
  last = performance.now(); frame = requestAnimationFrame(tick); $('play').textContent = 'Pause';
};
// No automatic motion. In reduced motion mode the first action steps, and Play still works on request.
const preferSteps = () => {
  pause();
  if (reduced.matches) $('play').before($('step'));
  else $('play').after($('step'));
};
reduced.addEventListener('change', preferSteps);
document.addEventListener('visibilitychange', () => { if (document.hidden) pause(); });

for (const id of ['sinogram', 'phantom', 'profile']) {
  const canvas = $(id);
  const pick = e => {
    flush();
    const r = canvas.getBoundingClientRect(), x = (e.clientX - r.left) / r.width, y = (e.clientY - r.top) / r.height;
    if (id === 'sinogram') return select(position(x, model.angles), position(1 - y, detectors));
    const theta = data.angles[model.angle];
    const t = extent * ((2 * x - 1) * Math.cos(theta) + (1 - 2 * y) * Math.sin(theta));
    select(model.angle, position(id === 'phantom' ? (t + 1) / 2 : x, detectors));
  };
  canvas.onpointerdown = e => { if (!e.isPrimary || e.button !== 0) return; canvas.setPointerCapture(e.pointerId); pick(e); };
  canvas.onpointermove = e => { if (canvas.hasPointerCapture(e.pointerId)) pick(e); };
}
build(); preferSteps();
new ResizeObserver(() => { if (!pending) render(); }).observe($('phantom'));
dispatchEvent(new CustomEvent('lab-ready', { detail: { link } }));
