// Records the moving card of a lab, and the still under it:
//
//     npm install --prefix PACKAGES @napi-rs/canvas
//     node record.mjs MATHKIT PACKAGES diffusion OUT
//     node record.mjs MATHKIT PACKAGES tomography OUT
//
// It writes OUT/<name>.mp4 and OUT/<name>.webp, drawn by the lab's own code in MATHKIT, a clone of main. The still is the first picture of
// the clip, so nothing jumps when it begins, and the end fades into the beginning. It needs ffmpeg with libx264 and libwebp, and the words
// of the diffusion lab need Arial, Helvetica or Liberation Sans in bold.
import { pathToFileURL } from 'node:url';
import { spawn } from 'node:child_process';
import { createRequire } from 'node:module';
import { join, resolve } from 'node:path';

const [kit, packages, name, out] = process.argv.slice(2).map((it, i) => i === 2 ? it : resolve(it));
const { createCanvas } = createRequire(join(packages, 'node_modules/x.js'))('@napi-rs/canvas');
const [WIDTH, HEIGHT, FPS, SCALE, FADE] = [640, 400, 30, 1.5, 21]; // points, pictures a second, pixels to a point, pictures

/** Each gives the seconds it lasts, how hard it is squeezed (x264's crf), and `next(c)`, which draws the picture and goes on by one. */
const labs = {
  // A half turn of the detector. Every column, graph and image comes from the lab.
  async tomography() {
    const from = name => import(pathToFileURL(join(kit, 'labs/tomography', name + '.js')));
    const { defaults, scan } = await from('scan'), { drawings } = await from('draw');
    const data = scan(defaults), draw = drawings(data, createCanvas);
    let frame = 0;
    const seconds = 8;
    return { seconds, crf: 21, next(c) {
      const t = Math.min(1, Math.max(0, (frame++ - 14) / (seconds * FPS - 46)));
      const k = Math.min(defaults.angles - 1, Math.floor(t * defaults.angles));
      const selected = t === 0 ? defaults.angle : k;
      const count = t === 0 ? defaults.angles : k + 1;
      const detector = Math.round(defaults.detector + 14 * Math.sin(4 * Math.PI * t));
      c.fillStyle = '#213448'; c.fillRect(0, 0, WIDTH, HEIGHT);
      const tile = (x, y, w, h, paint) => {
        c.save(); c.translate(x, y); c.beginPath(); c.rect(0, 0, w, h); c.clip(); paint(); c.restore();
      };
      tile(0, 0, 319, 319, () => draw.object(c, 319, selected, detector));
      tile(321, 0, 319, 319, () => draw.reconstruction(c, 319, count));
      tile(0, 321, 319, 79, () => draw.sinogram(c, 319, 79, selected, detector, count));
      tile(321, 321, 319, 79, () => draw.profile(c, 319, 79, selected, detector));
    } };
  },
  // The page itself, with a stand-in for the browser: its two words spread, steps beyond the limit cover them with a checkerboard, and shorter
  // ones wipe it away again. The clip begins under the checkerboard.
  async diffusion() {
    const colours = { cold: '#2f9bff', hot: '#ff7a2e', band: '#63c8ea', low0: '#0b3f7a', low1: '#a6e6ff', high0: '#8a2208', high1: '#ffe08a', ink: '#f1eff6', text: '#cfccd9', soft: '#a9a6b6', line: '#34323f', edge: '#5d5a6b', well: '#0d0c11', accent: '#f29ac4', sans: 'Arial, sans-serif' };
    const parts = {}, queue = [];
    let now = 0;
    const plain = () => ({ style: {}, children: [], classList: { toggle() {} }, setAttribute() {}, addEventListener() {}, append() {} });
    const part = id => parts[id] ??= { ...plain(), parentElement: { clientWidth: 320, querySelector: () => ({}) } };
    const canvas = () => Object.assign(createCanvas(1, 1), { style: {}, setAttribute() {}, addEventListener() {}, parentElement: { clientWidth: 320 } });
    parts.sheet = canvas();
    parts.gain = canvas();
    Object.defineProperty(part('percent'), 'valueAsNumber', { get() { return Number(this.value); } });
    parts.percent.value = '80';
    const stand = { document: { getElementById: part, querySelector: plain, querySelectorAll: () => [], createElement: it => it === 'canvas' ? canvas() : plain(), addEventListener() {}, documentElement: {}, hidden: false }, location: { search: '' }, devicePixelRatio: 1,
      requestAnimationFrame: f => queue.push(f), cancelAnimationFrame() { queue.length = 0; }, dispatchEvent() {}, matchMedia: () => ({ addEventListener() {} }),
      MutationObserver: class { observe() {} }, ResizeObserver: class { observe() {} }, getComputedStyle: () => ({ getPropertyValue: it => colours[it.slice(2)] }) };
    for (const [key, value] of Object.entries(stand)) Object.defineProperty(globalThis, key, { value, configurable: true, writable: true });
    await import(join(kit, 'labs/diffusion/lab.js'));
    // One round: the length of a step from each second on, in per cent of the limit. The words come back where it starts again.
    const ROUND = 6, BLEND = 14, START = 1.8, script = [[0, 106], [2.6, 90], [4.4, 80]];
    const card = () => { const it = createCanvas(WIDTH * SCALE, HEIGHT * SCALE), c = it.getContext('2d'); c.imageSmoothingEnabled = false; c.drawImage(parts.sheet, 0, 0, it.width, it.height); return it; };
    let at = 0, last;
    const on = () => {
      if (at % (ROUND * FPS) === 0) { last = at ? card() : undefined; parts.again.onclick(); parts.play.onclick(); }
      const seconds = at++ % (ROUND * FPS) / FPS;
      parts.percent.value = String(script.findLast(([from]) => seconds >= from)[1]);
      now += 500 / FPS; // half as fast as on the page
      for (const f of queue.splice(0)) f(now);
    };
    while (at <= START * FPS) on();
    return { seconds: ROUND, crf: 27, next(c) {
      c.drawImage(card(), 0, 0, WIDTH, HEIGHT);
      const into = at % (ROUND * FPS);
      if (last && into && into <= BLEND) { c.globalAlpha = 1 - into / (BLEND + 1); c.drawImage(last, 0, 0, WIDTH, HEIGHT); c.globalAlpha = 1; }
      on();
    } };
  },
};

function encoder(file, ...options) {
  const it = spawn('ffmpeg', ['-y', '-v', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba', '-s', `${WIDTH * SCALE}x${HEIGHT * SCALE}`, '-r', String(FPS), '-i', '-', ...options, file], { stdio: ['pipe', 'inherit', 'inherit'] });
  const closed = new Promise((done, fail) => { it.on('error', fail); it.on('close', code => code ? fail(new Error(`ffmpeg stopped with ${code}`)) : done()); });
  return { add: picture => new Promise(done => it.stdin.write(picture) ? done() : it.stdin.once('drain', done)), end: () => (it.stdin.end(), closed) };
}
const { seconds, crf, next } = await labs[name](), first = [], n = seconds * FPS;
const film = encoder(join(out, `${name}.mp4`), '-vf', 'scale=out_color_matrix=bt709:out_range=tv,format=yuv420p', '-c:v', 'libx264', '-preset', 'slower', '-crf', String(crf), '-refs', '4',
  '-colorspace', 'bt709', '-color_primaries', 'bt709', '-color_trc', 'iec61966-2-1', '-color_range', 'tv', '-movflags', '+faststart');
for (let i = 0; i < n + FADE; i++) {
  const canvas = createCanvas(WIDTH * SCALE, HEIGHT * SCALE), c = canvas.getContext('2d');
  c.scale(SCALE, SCALE);
  c.imageSmoothingEnabled = false;
  next(c);
  const picture = Buffer.from(c.getImageData(0, 0, canvas.width, canvas.height).data);
  if (!i) {
    first[0] = picture;
    const still = encoder(join(out, `${name}.webp`), '-frames:v', '1', '-vf', 'scale=640:400:flags=lanczos', '-pix_fmt', 'yuv420p', '-c:v', 'libwebp', '-quality', '82', '-compression_level', '6');
    await still.add(picture);
    await still.end();
  }
  const s = Math.max(0, (i - n + 1) / (FADE + 1)); // the end turns into the first picture
  if (s) for (let k = 0; k < picture.length; k++) picture[k] += (first[0][k] - picture[k]) * s;
  await film.add(picture);
}
await film.end();
