import { settings, scan, extent, detectors, inView, size } from './scan.js';
import { drawings, projectionLimit } from './draw.js';

const $ = id => document.getElementById(id);
const position = (x, n) => Math.min(n - 1, Math.max(0, Math.floor(x * n)));
const signed = v => (v < 0 ? '−' : v > 0 ? '+' : '') + Math.abs(v).toFixed(3);
const make = (width, height) => Object.assign(document.createElement('canvas'), { width, height });
const reduced = matchMedia('(prefers-reduced-motion: reduce)');
const query = new URLSearchParams(location.search);
const model = settings(query);
const readPixel = key => /^\d+$/.test(query.get(key)) && +query.get(key) < size ? +query.get(key) : Math.floor(size / 2);
const probe = { x: readPixel('px'), y: readPixel('py') };
const link = () => new URLSearchParams({ ...model, px: probe.x, py: probe.y }).toString();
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
  paintReconstruction();
  $('progress').textContent = model.shown + ' of ' + model.angles;
  $('complete').disabled = model.shown === model.angles;
}
function paintReconstruction() {
  const [c, w] = surface('reconstruction');
  const stats = draw.reconstruction(c, w, model.shown, probe);
  $('reconstruction-values').textContent = `Range ${signed(stats.min)} to ${signed(stats.max)}; ${stats.below} below −1, ${stats.above} above +1 (${size * size} pixels).`;
  const centre = i => extent * ((i + .5) * 2 / size - 1);
  $('pixel-x').value = probe.x; $('pixel-y').value = probe.y;
  $('pixel-x-out').value = signed(centre(probe.x)); $('pixel-y-out').value = signed(centre(probe.y));
  $('pixel-x').setAttribute('aria-valuetext', 'Column ' + probe.x + ', x ' + signed(centre(probe.x)));
  $('pixel-y').setAttribute('aria-valuetext', 'Row ' + probe.y + ', y ' + signed(centre(probe.y)));
  $('pixel-reading').textContent = 'Density at this pixel: ' + signed(data.image(model.shown)[probe.y * size + probe.x]);
}
function inspect(x, y) {
  flush(); pause(); probe.x = x; probe.y = y; paintReconstruction();
}
function build() {
  const { angles, span, filter } = model;
  $('angles').value = $('angles-out').value = angles;
  $('coverage').value = span; $('coverage-out').value = span + '°';
  $('coverage').setAttribute('aria-valuetext', span + '°');
  $('span-label').textContent = '0° to ' + span + '°';
  $('span-end').textContent = span + '°';
  $('sampling').textContent = `${detectors} detector centres (Δt = ${(2 / detectors).toFixed(5)}); ${angles} midpoint angles (Δθ = ${(span / angles).toFixed(3)}°); detector Nyquist = ${detectors / 4} cycles/unit. Image: ${size} × ${size} on [−${extent}, +${extent}]². Missing directions: ${180 - span}°.`;
  $('projection-scale').textContent = `Projection and sinogram: fixed signed scale ±${projectionLimit.toFixed(3)} integral units, across all views. Detector range −1 (bottom/left) to +1 (top/right).`;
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
$('again').onclick = () => {
  probe.x = probe.y = Math.floor(size / 2);
  change(settings(new URLSearchParams()));
};
$('pixel-x').oninput = e => inspect(e.target.valueAsNumber, probe.y);
$('pixel-y').oninput = e => inspect(probe.x, e.target.valueAsNumber);
$('export').onclick = () => {
  flush(); pause();
  try {
    const snapshot = { kind: 'MathKit synthetic tomography', state: { ...model, px: probe.x, py: probe.y },
      units: 'Detector half-range 1; density signed; projection angle radians; row order bottom to top.',
      detectorCentres: data.detectors, angleCentres: data.angles, projections: data.projections,
      reconstruction: { side: size, halfExtent: extent, rowMajorBottomToTop: Array.from(data.image(model.shown)) } };
    const url = URL.createObjectURL(new Blob([JSON.stringify(snapshot, null, 2)], { type: 'application/json' }));
    const a = document.createElement('a'); a.href = url; a.download = 'mathkit-tomography.json'; a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
    $('export-status').textContent = 'Exported raw projections and current reconstruction.';
  } catch { $('export-status').textContent = 'Export unavailable in this browser. Try the shared link instead.'; }
};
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
  const less = (document.documentElement.dataset.motion ?? (reduced.matches ? 'less' : 'usual')) === 'less';
  if (less) $('play').before($('step')); else $('play').after($('step'));
  $('motion-status').textContent = less ? 'Less motion: use Step; Play remains an explicit choice.' : '';
};
reduced.addEventListener('change', preferSteps);
addEventListener('physics-kits-motion', preferSteps);
document.addEventListener('visibilitychange', () => { if (document.hidden) pause(); });

for (const id of ['sinogram', 'phantom', 'profile', 'reconstruction']) {
  const canvas = $(id);
  const pick = e => {
    flush();
    const r = canvas.getBoundingClientRect(); if (!r.width || !r.height) return;
    const x = (e.clientX - r.left) / r.width, y = (e.clientY - r.top) / r.height;
    if (id === 'sinogram') return select(position(x, model.angles), position(1 - y, detectors));
    if (id === 'reconstruction') return inspect(position(x, size), position(1 - y, size));
    const theta = data.angles[model.angle];
    const t = extent * ((2 * x - 1) * Math.cos(theta) + (1 - 2 * y) * Math.sin(theta));
    select(model.angle, position(id === 'phantom' ? (t + 1) / 2 : x, detectors));
  };
  let contact = null;
  canvas.onpointerdown = e => {
    if (!e.isPrimary || e.button !== 0 || contact) return;
    contact = { id: e.pointerId, x: e.clientX, y: e.clientY, touch: e.pointerType === 'touch', moved: false };
    // Touch commits only on a short tap. Let vertical scrolling and pinch zoom pass through.
    if (!contact.touch) { canvas.setPointerCapture(e.pointerId); pick(e); }
  };
  canvas.onpointermove = e => {
    if (contact?.id !== e.pointerId) return;
    if (contact.touch) contact.moved ||= Math.hypot(e.clientX - contact.x, e.clientY - contact.y) > 8;
    else if (canvas.hasPointerCapture(e.pointerId)) pick(e);
  };
  canvas.onpointerup = e => {
    if (contact?.id !== e.pointerId) return;
    if (contact.touch && !contact.moved && Math.hypot(e.clientX - contact.x, e.clientY - contact.y) <= 8) pick(e);
    contact = null;
  };
  canvas.onpointercancel = canvas.onlostpointercapture = e => { if (contact?.id === e.pointerId) contact = null; };
}
build(); preferSteps();
new ResizeObserver(() => { if (!pending) render(); }).observe($('phantom'));
dispatchEvent(new CustomEvent('lab-ready', { detail: { link } }));
