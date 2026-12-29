import { periodicDiffusion, diffusionGain } from '../../js/numerical-analysis/index.js';

const byId = id => document.getElementById(id);
const svg = document.querySelector('.stage svg');
const inputs = [...document.querySelectorAll('.panel input')];
const query = new URLSearchParams(location.search);
const link = () => new URLSearchParams(inputs.map(input => [input.id, input.value])).toString();

function draw() {
  const [n, percent, steps] = inputs.map(input => input.valueAsNumber);
  const grid = periodicDiffusion([n], [1], 1);
  const dt = percent / 100 * grid.maxStep;
  // The selected fraction gives the exact product Δt r_max / 2, including at equality.
  const gain = diffusionGain(2, percent / 100);
  const amplitude = gain ** steps;
  const k = grid.fastest[0];
  const width = Math.max(280, svg.clientWidth);
  const stack = width < 570;
  const frame = stack ? width : width / 2;
  const height = stack ? 213 : Math.min(375, frame * 0.85);
  const scale = Math.max(1, Math.abs(amplitude));

  function plot(mode, value, title, dx, dy) {
    const X = j => 42 + j / n * (frame - 63);
    const Y = y => height / 2 + 4 - y / scale * (height / 2 - 44);
    const samples = Array.from({ length: n + 1 }, (_, j) => Math.cos(2 * Math.PI * mode * (j % n) / n));
    const points = a => samples.map((z, j) => X(j) + ',' + Y(a * z)).join(' ');
    return `<g transform="translate(${dx} ${dy})">
      <text x="14" y="24">${title} · k = ${mode}</text>
      ${[-scale, 0, scale].map(y => `
        <path d="M${X(0)} ${Y(y)} H${X(n)}" stroke="var(--line)"/>
        <text x="35" y="${Y(y) + 5}" text-anchor="end">${Number(y.toFixed(1))}</text>`).join('')}
      <polyline points="${points(1)}" fill="none" stroke="var(--soft)" stroke-width="1.6" stroke-dasharray="5 4"/>
      <polyline points="${points(value)}" fill="none" stroke="var(--wave)" stroke-width="2"/>
      ${samples.map((z, j) => `<circle cx="${X(j)}" cy="${Y(value * z)}" r="3.4" fill="var(--wave)"/>`).join('')}
      <text x="${X(0)}" y="${height - 12}" text-anchor="middle">0</text>
      <text x="${X(n / 2)}" y="${height - 12}" text-anchor="middle">Cell index</text>
      <text x="${X(n)}" y="${height - 12}" text-anchor="middle">${n}</text>
    </g>`;
  }
  svg.setAttribute('viewBox', `0 0 ${width} ${height * (stack ? 2 : 1)}`);
  svg.innerHTML = plot(0, 1, 'Constant', 0, 0) + plot(k, amplitude, 'Fastest', stack ? 0 : frame, stack ? height : 0);
  for (const input of inputs) input.parentElement.querySelector('output').value = input.value + (input.id === 'percent' ? '%' : '');
  byId('limit').textContent = grid.maxStep.toFixed(5);
  byId('dt').textContent = dt.toFixed(5);
  byId('gain').textContent = gain.toFixed(2);
  byId('amplitude').textContent = Number(amplitude.toPrecision(4)).toString();
  byId('next').disabled = steps === Number(byId('steps').max);
  const [heading, explanation] = percent > 100 ? ['Unstable', 'The fastest mode reverses and grows at each step. A heat equation should smooth out this wave.'] :
    percent === 100 ? ['On the stability boundary', 'The fastest mode reverses without shrinking. The numerical solution stays bounded but fails to diffuse this wave.'] :
    percent === 0 ? ['No elapsed time', 'With zero step size, every mode stays at its initial value.'] :
    percent === 50 ? ['Gone in one step', 'The gain is zero. One step erases this fastest mode completely.'] :
    ['Stable decay', gain < 0 ? 'The fastest wave shrinks but reverses at each step.' : 'The fastest wave shrinks without reversing.'];
  byId('state').textContent = heading;
  byId('why').textContent = explanation + ' The constant mode always has gain one.';
}

for (const input of inputs) {
  if (query.has(input.id)) input.value = query.get(input.id);
  input.oninput = draw;
}
for (const button of document.querySelectorAll('[data-fraction]')) {
  button.onclick = () => { byId('percent').value = button.dataset.fraction; draw(); };
}
byId('next').onclick = () => { byId('steps').stepUp(); draw(); };
byId('reset').onclick = () => { inputs.forEach(input => input.value = input.defaultValue); draw(); };
new ResizeObserver(draw).observe(svg.parentElement);
draw();
dispatchEvent(new CustomEvent('lab-ready', { detail: { link } }));
