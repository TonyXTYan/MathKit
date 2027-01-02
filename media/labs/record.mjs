// Records the moving card of a lab, and the still under it:
//
//     npm install --prefix PACKAGES @napi-rs/canvas
//     node record.mjs MATHKIT PACKAGES diffusion OUT
//
// It writes OUT/<name>.mp4 and OUT/<name>.webp, drawn by the lab's own code in MATHKIT, a clone of main. The still is the first picture of
// the clip, so nothing jumps when it begins, and the end fades into the beginning. It needs ffmpeg with libx264 and libwebp, and the words
// of the diffusion lab and the digits of the digit lab need Arial, Helvetica or Liberation Sans in bold.
import { spawn } from 'node:child_process';
import { createRequire } from 'node:module';
import { join, resolve } from 'node:path';

const [kit, packages, name, out] = process.argv.slice(2).map((it, i) => i === 2 ? it : resolve(it));
const { createCanvas } = createRequire(join(packages, 'node_modules/x.js'))('@napi-rs/canvas');
const [WIDTH, HEIGHT, FPS, SCALE, FADE] = [640, 400, 30, 1.5, 21]; // points, pictures a second, pixels to a point, pictures

/** Each gives the seconds it lasts, how hard it is squeezed (x264's crf), and `next(c)`, which draws the picture and goes on by one. */
const labs = {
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
  // A pen writes a 2 and then a 3, and each goes through the network as on the page: into 64 numbers, through the 20 hidden neurons, to the ten answers.
  // The digits, the way through and every number are the lab's own. The clip begins where the 3 has been read.
  async digits() {
    const from = it => import(join(kit, it)), { readFileSync } = await import('node:fs');
    const { countDots, digitForward, parseDigitModel, scanDots } = await from('js/probability/index.js'), { DIGITS, begun, placed } = await from('labs/digits/hand.js'), { length, passAt } = await from('labs/digits/pass.js'), { brushes } = await from('labs/digits/scene.js');
    const model = parseDigitModel(readFileSync(join(kit, 'data/digits/mlp.tsv'), 'utf8')), PEN = 0.08;
    const colours = { for: '#ff8a3d', against: '#3f9dff', ink: '#f1eff6', text: '#cfccd9', soft: '#a9a6b6', line: '#34323f', edge: '#5d5a6b', well: '#15131b', paper: '#000', accent: '#f29ac4', sans: 'Arial, sans-serif' };
    const rgb = it => [1, 3, 5].map(i => parseInt(it.slice(i, i + 2), 16)), mix = (a, b, s) => a.map((v, i) => Math.round(v + (b[i] - v) * s)), well = rgb(colours.well);
    const signed = (value, full) => mix(well, rgb(value < 0 ? colours.against : colours.for), Math.min(1, Math.abs(value) / full) ** 0.7), grey = cell => mix(well, rgb(colours.ink), (cell / 16) ** 0.9);
    const { cells, text, fill } = brushes({ grey, signed, colour: () => colours });
    const digits = [[2, 0], [3, 0]].map(([digit, way]) => {
      const strokes = placed(DIGITS[digit][way], 0.76, 0.12, 0.04), ink = countDots(scanDots(strokes, PEN)), forward = digitForward(model, ink.map(a => a / 16));
      if (forward.prediction !== digit) throw new Error(`the ${digit} is read as ${forward.prediction}`);
      return { digit, way, ink, forward };
    });
    const WRITE = 1.1, WAY = 3.5, HOLD = 1.1, CLEAR = 0.3, ROUND = WRITE + WAY + HOLD + CLEAR; // seconds
    const PAD = [26, 37, 150], SEEN = [41, 219, 120], tile = j => [232 + j % 4 * 56, 37 + Math.floor(j / 4) * 70, 46], row = i => 39 + i * 34.6 + 8;
    let at = Math.round((2 * ROUND - CLEAR - HOLD + 0.1) * FPS);
    return { seconds: 2 * ROUND, crf: 24, next(c) {
      const seconds = at++ / FPS % (2 * ROUND), { digit, way, ink, forward } = digits[Math.floor(seconds / ROUND)], t = seconds % ROUND;
      const gone = Math.max(0, (t - ROUND + CLEAR) / CLEAR), clock = (t - WRITE) / WAY * length(2), it = passAt(model, forward, Math.max(0, clock)), started = clock > 0;
      fill(c, '#000', 0, 0, WIDTH, HEIGHT);
      // the drawing, and its 64 numbers as far as the pen has come
      fill(c, colours.well, PAD[0], PAD[1], PAD[2], PAD[2]);
      const strokes = placed(begun(DIGITS[digit][way], Math.min(1, Math.max(0.02, t / (WRITE - 0.15)))), 0.76, 0.12, 0.04), faded = 1 - gone;
      Object.assign(c, { strokeStyle: colours.ink, lineWidth: PEN * PAD[2], lineCap: 'round', lineJoin: 'round', globalAlpha: faded });
      for (const stroke of strokes) {
        c.beginPath();
        stroke.forEach(([x, y], i) => c[i ? 'lineTo' : 'moveTo'](PAD[0] + x * PAD[2], PAD[1] + y * PAD[2]));
        if (stroke.length === 1) c.lineTo(PAD[0] + stroke[0][0] * PAD[2], PAD[1] + stroke[0][1] * PAD[2]);
        c.stroke();
      }
      c.globalAlpha = 1;
      const now = started ? ink : countDots(scanDots(strokes, PEN));
      cells(c, now.map(a => a * faded), ...SEEN);
      // what goes along the lines, the strongest only
      const out = forward.layers[0].usedActivation, most = Math.max(...out), reach = it.phase === 'weigh' ? it.n : 64, added = it.phase === 'weigh' || it.phase === 'pass' ? 0 : it.phase === 'add' ? it.n : 20;
      const curve = (ax, ay, bx, by, value, full, strong = 1) => {
        const s = Math.min(1, Math.abs(value) / full);
        if (s < 0.12) return;
        Object.assign(c, { strokeStyle: value < 0 ? colours.against : colours.for, globalAlpha: (0.08 + 0.5 * s * s) * strong * faded, lineWidth: 0.6 + 1.8 * s });
        c.beginPath(); c.moveTo(ax, ay); c.bezierCurveTo((ax + bx) / 2, ay, (ax + bx) / 2, by, bx, by); c.stroke();
      };
      if (started) {
        for (let j = 0; j < 20; j++) for (let k = 0; k < reach; k++) {
          const [x, y, w] = tile(j), fresh = it.phase === 'weigh' && k >= reach - 3, value = model[0].weights[j][k] * ink[k] / 16;
          curve(SEEN[0] + SEEN[2] + 2, SEEN[1] + (k + 0.5) / 64 * SEEN[2], x - 2, y + w / 2, fresh ? value * 2 : value, fresh ? 1.4 : 3.2, fresh ? 1.3 : 0.8);
        }
        for (let j = 0; j < added; j++) for (let i = 0; i < 10; i++) { const [x, y, w] = tile(j); curve(x + w + 2, y + w / 2, 484, row(i), model[1].weights[i][j] * out[j], 7, it.done && i !== digit ? 0.3 : 1.2); }
        c.globalAlpha = 1;
      }
      // the hidden neurons: what each finds, and the glow of what it passes on
      for (let j = 0; j < 20; j++) {
        const [x, y, w] = tile(j), lit = started && it.hidden[j].out !== null ? it.hidden[j].out / most * faded : 0;
        fill(c, '#000', x - 2, y - 2, w + 4, w + 4);
        if (lit > 0.02) { c.save(); Object.assign(c, { shadowColor: colours.for, shadowBlur: 26 * lit, globalAlpha: Math.min(1, lit * 1.2), fillStyle: colours.for }); c.fillRect(x - 1.5, y - 1.5, w + 3, w + 3); c.restore(); }
        const weights = model[0].weights[j];
        fill(c, '#000', x, y, w, w);
        cells(c, weights.map((v, k) => started && k < reach ? v * (ink[k] / 16 * faded + 0.25 * gone) : v * 0.25), x, y, w, { full: 1.6 });
      }
      // the ten answers
      const shares = it.shares;
      for (let i = 0; i < 10; i++) {
        const y = row(i), share = (shares?.[i] ?? 0) * faded, best = it.done && i === digit && gone < 0.5;
        text(c, String(i), 498, y, { align: 'center', size: best ? 25 : 20, bold: best, paint: best ? colours.accent : colours.text });
        fill(c, colours.well, 518, y - 6, 98, 12);
        fill(c, best ? colours.accent : colours.soft, 518, y - 6, 98 * share, 12);
      }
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
