// The tutorial on the page: a wall of scans, one of them large beside it, a few words and something to press in each part.
import { DigitLearner } from '../../js/probability/index.js';
import { a as one, AMOUNTS, LONG, PARTS, RATE, SEED, average, counts, number, percent, practised, right, wall, without } from './lessons.js';

const PACE = 80; // steps of practice a second, slow enough to watch
const byId = id => document.getElementById(id);
const say = (id, text) => { const it = byId(id); if (it.textContent !== text) it.textContent = text; };

/** `sheet`, `grey`, `still` and `colour` are the lab's own, and `leave` opens its Learn. */
export function tutorial({ sheet, grey, still, colour, leave }) {
  const walls = byId('wall'), big = byId('big'), sizes = byId('sizes'), act = byId('act');
  let scans, practice, test, step = 0, picked = 7;
  let hidden = true, asked = 0, hits = 0; // the second part: the answer isn't out yet
  let looked = false, sorted = false, over = null; // the digit whose scans are laid over each other
  let learner = null, practising = false, owed = 0;
  let tested = false, tries = new Map(), amount = null, gone = null, lack = null;
  let marks = new Map(); // what the network of this part reads, for the scans that it was asked
  let layout = null, from = null, moved = 1, frame = 0, last = 0;

  // ---- what stands on the wall ----

  const all = n => Array.from({ length: n }, (_, i) => i);
  function groups() {
    const first = practice.length, kept = test.map((_, i) => first + i);
    if (step === 2 && sorted) return [{ ids: all(first), row: id => scans[id].digit }];
    if (step === 4) return [{ title: tested ? 'The test set: framed ones are misread' : 'The test set, kept back', ids: kept }, { title: 'The training set', ids: all(first) }];
    if (step === 5 && amount) return [{ title: 'The test set: framed ones are misread', ids: kept }, { title: `The ${number(amount)} scans that it practised on`, ids: all(amount) }];
    if (step === 6 && lack) return [
      { title: `The ${lack.all} scans of ${one(gone)} in the test, by what it reads in them`, ids: kept.filter(id => scans[id].digit === gone), row: id => marks.get(id) },
      { title: `The training set, with every ${gone} taken out`, ids: all(first).filter(id => scans[id].digit !== gone), row: id => scans[id].digit },
    ];
    if (step === 6) return [{ title: 'The training set', ids: all(first), row: id => scans[id].digit }];
    return [{ ids: all(first) }];
  }
  /** Puts the scans in their new places, and lets those that were on the wall before walk there. */
  function arrange() {
    from = layout && !still() ? { place: where(), size: layout.size } : null;
    layout = null;
    moved = from ? 0 : 1;
    wake();
  }
  const ease = s => s * s * (3 - 2 * s);
  function where() {
    if (!from || moved >= 1) return layout.place;
    const s = ease(moved), now = new Map();
    for (const [id, [x, y]] of layout.place) { const was = from.place.get(id); now.set(id, was ? [was[0] + (x - was[0]) * s, was[1] + (y - was[1]) * s] : [x, y]); }
    return now;
  }

  // ---- pictures ----

  let atlas = null, inked = ''; // every scan once, a dot for a cell
  const ACROSS = 60;
  function ink() {
    const { ink: dark, well } = colour().rgb, kind = `${dark}|${well}`;
    if (kind === inked) return;
    inked = kind;
    atlas ??= document.createElement('canvas');
    Object.assign(atlas, { width: ACROSS * 8, height: Math.ceil(scans.length / ACROSS) * 8 });
    const c = atlas.getContext('2d'), shades = Array.from({ length: 17 }, (_, a) => grey(a));
    scans.forEach(({ cells }, id) => {
      const it = c.createImageData(8, 8);
      cells.forEach((a, k) => it.data.set([...shades[a], 255], k * 4));
      c.putImageData(it, id % ACROSS * 8, Math.floor(id / ACROSS) * 8);
    });
  }

  function drawWall() {
    const width = walls.clientWidth;
    if (!width) return;
    if (!layout || layout.width !== width) {
      if (layout) { from = null; moved = 1; } // the window has another width now
      layout = { ...wall(groups(), width), width };
      walls.style.height = `${layout.height}px`;
    }
    ink();
    const { c } = sheet(walls, layout.height), { size } = layout, now = where(), side = size - Math.max(1, size * 0.08), its = colour(), known = marks.size > 0;
    c.imageSmoothingEnabled = false;
    c.font = `14px ${its.sans || 'sans-serif'}`;
    c.textAlign = 'left';
    c.textBaseline = 'alphabetic';
    c.fillStyle = its.soft;
    for (const { text, y } of layout.titles) c.fillText(text, layout.edge, y, width - layout.edge);
    c.textBaseline = 'middle';
    c.textAlign = 'center';
    c.fillStyle = its.text;
    c.font = `600 15px ${its.sans || 'sans-serif'}`;
    for (const { text, y } of layout.names) c.fillText(text, 10, y);
    const wrong = [];
    for (const [id, [x, y]] of now) {
      const read = marks.get(id), fine = known && read === scans[id].digit;
      c.globalAlpha = (fine ? 0.3 : known && read === undefined ? 0.65 : 1) * (from && !from.place.has(id) ? ease(moved) : 1);
      c.drawImage(atlas, id % ACROSS * 8, Math.floor(id / ACROSS) * 8, 8, 8, x, y, side, side);
      if (known && read !== undefined && !fine && step !== 6) wrong.push([x, y]);
    }
    c.globalAlpha = 1;
    c.strokeStyle = its.for;
    c.lineWidth = 1.5;
    for (const [x, y] of wrong) c.strokeRect(x + 0.25, y + 0.25, side - 0.5, side - 0.5);
    const at = over === null && now.get(picked);
    if (at) { c.strokeStyle = its.accent; c.lineWidth = 2.5; c.strokeRect(at[0] - 1.5, at[1] - 1.5, side + 3, side + 3); }
    walls.setAttribute('aria-label', `A wall of ${number(now.size)} scans. The arrow keys go from one to the next. ${byId('whose').textContent}. ${byId('meant').textContent}`);
  }

  function drawBig() {
    const { c, width } = sheet(big), size = width / 8, its = colour(), cells = over === null ? scans[picked].cells : average(practice.filter(it => it.digit === over));
    c.font = `${Math.round(size * 0.46)}px ${its.sans || 'sans-serif'}`;
    c.textAlign = 'center';
    c.textBaseline = 'middle';
    cells.forEach((a, k) => {
      const x = k % 8 * size, y = Math.floor(k / 8) * size;
      c.fillStyle = `rgb(${grey(a).join(' ')})`;
      c.fillRect(x, y, size - 0.7, size - 0.7);
      if (step === 1) { c.fillStyle = a > 6 ? its.paper : its.text; c.fillText(a, x + size / 2, y + size / 2 + 1); }
    });
  }

  function drawSizes() {
    sizes.hidden = step !== 5 || !tries.size;
    if (sizes.hidden) return;
    const { c, width, height } = sheet(sizes, 190), its = colour(), left = 48, low = height - 34, top = 34;
    const X = n => left + 24 + (width - left - 64) * Math.log(n / 10) / Math.log(100), Y = s => low - (low - top) * (s - 0.4) / 0.6;
    c.font = `13px ${its.sans || 'sans-serif'}`;
    c.lineWidth = 1;
    c.strokeStyle = its.line;
    c.fillStyle = its.soft;
    c.textAlign = 'right';
    c.textBaseline = 'middle';
    for (const s of [0.4, 0.6, 0.8, 1]) { c.beginPath(); c.moveTo(left, Y(s)); c.lineTo(width - 10, Y(s)); c.stroke(); c.fillText(`${Math.round(100 * s)}%`, left - 8, Y(s)); }
    c.textAlign = 'center';
    for (const n of AMOUNTS) c.fillText(number(n), X(n), low + 14);
    c.textAlign = 'left';
    c.fillText('scans', left - 40, low + 14);
    const done = AMOUNTS.filter(n => tries.has(n));
    for (const [key, name, paint, dash, x] of [['known', 'practised on', its.soft, [5, 4], left], ['fresh', 'never seen', its.accent, [], left + 130]]) {
      Object.assign(c, { strokeStyle: paint, fillStyle: paint, lineWidth: 2.2 });
      c.setLineDash(dash);
      c.beginPath();
      done.forEach((n, i) => c[i ? 'lineTo' : 'moveTo'](X(n), Y(tries.get(n)[key])));
      c.moveTo(x, 16); c.lineTo(x + 22, 16);
      c.stroke();
      c.setLineDash([]);
      for (const n of done) { c.beginPath(); c.arc(X(n), Y(tries.get(n)[key]), n === amount ? 5.5 : 4, 0, 7); c.fill(); }
      c.fillStyle = its.text;
      c.fillText(name, x + 28, 16);
    }
    sizes.setAttribute('aria-label', done.map(n => `${number(n)} scans: ${percent(tries.get(n).fresh * test.length, test.length)} of those never seen`).join('. '));
  }

  // ---- words ----

  const meant = id => `The answer: ${scans[id].digit}`;
  function words() {
    say('where', `Tutorial, part ${step + 1} of ${PARTS.length}`);
    say('topic', PARTS[step].name);
    say('telling', PARTS[step].tells);
    const set = picked < practice.length ? `Scan ${number(picked + 1)} of the training set` : `Scan ${number(picked - practice.length + 1)} of the test set`;
    say('whose', over === null ? set : `All ${counts(practice)[over]} scans of ${one(over)}, laid over each other`);
    const read = marks.get(picked), digit = scans[picked].digit;
    say('meant', over !== null ? 'Dark and light where most of them agree, and grey where they differ.' : step === 1 && hidden ? 'The answer: ?' : read === undefined ? meant(picked) : `${meant(picked)}. The network reads ${read === digit ? `${one(read)} too` : `${one(read)}`}.`);
    big.setAttribute('aria-label', over !== null ? byId('whose').textContent : step === 1 ? `64 numbers, row by row: ${Array.from({ length: 8 }, (_, r) => scans[picked].cells.slice(r * 8, r * 8 + 8).join(' ')).join('; ')}` : byId('whose').textContent);
    say('came', came());
  }
  function came() {
    if (step === 0) return looked ? `Whoever wrote this one meant ${one(scans[picked].digit)}. Each example is such a pair, a picture and its answer. Without the answer the network couldn’t tell whether it had read the picture well.` : '';
    if (step === 1) {
      if (hidden) return asked ? `You have read ${hits} of ${asked}.` : '';
      return `It is ${one(scans[picked].digit)}. You have read ${hits} of ${asked}. The 64 numbers can be hard to read, and the network has nothing more to go by.`;
    }
    if (step === 2) {
      const many = counts(practice);
      return sorted ? `A fair mix: each digit has between ${Math.min(...many)} and ${Math.max(...many)} examples. Press a scan to lay all of its digit over each other. The network has to find what they share, although hardly two are written alike.` : '';
    }
    if (step === 3) {
      if (!learner?.steps) return learner ? `Before any practice it gets ${right(learner, practice)} of 1,000 right.` : '';
      const good = practice.length - [...marks].filter(([id, it]) => scans[id].digit !== it).length, rounds = Math.floor(learner.rounds);
      return `${rounds ? `It has been through the whole set ${rounds === 1 ? 'once' : `${rounds} times`}` : 'It is on its first time through the set'}, and gets ${number(good)} of 1,000 right.${learner.steps >= LONG ? ' Press a framed scan to see what it makes of it.' : ''}`;
    }
    if (step === 4) {
      if (!tested) return `Of the scans that it practised on, it gets ${percent(right(learner, practice), practice.length)} right.`;
      const good = right(learner, test);
      return `It reads ${number(good)} of the ${test.length} scans that it had never seen, which is ${percent(good, test.length)}. That is the number to believe. The ${percent(right(learner, practice), practice.length)} came from scans that it knew already.`;
    }
    if (step === 5) {
      if (!amount) return '';
      const { known, fresh } = tries.get(amount), good = percent(Math.round(fresh * test.length), test.length);
      return `${amount === 10 ? 'With ten scans, one of each digit' : `With ${number(amount)} scans`}, it gets ${percent(Math.round(known * amount), amount)} of its own scans right and ${good} of the new ones.${tries.size > 1 ? ' The gap between the two lines is what it only knows by heart. It is called overfitting, and more examples make it smaller.' : ' Try another number.'}`;
    }
    if (!lack) return '';
    const { read, all: many, most, others, rest } = lack;
    return `It has never seen ${one(gone)}, and ${read[gone] ? `reads only ${read[gone]} of the ${many} rightly` : `never says ${gone}`}. It takes ${read[most]} of the ${many} for ${one(most)}. Of the other digits it still reads ${percent(others, rest)}. A network knows only what its training set shows it, and it doesn’t notice what is missing.`;
  }

  // ---- buttons ----

  const button = (text, press, { main = false, digit = false, on } = {}) => {
    const it = Object.assign(document.createElement('button'), { type: 'button', textContent: text, onclick: press });
    it.classList.toggle('main', main);
    it.classList.toggle('digit', digit);
    if (on !== undefined) it.setAttribute('aria-pressed', on);
    return it;
  };
  let shown = '';
  function buttons() {
    const kind = [step, hidden, sorted, practising, learner?.steps > 0, learner?.steps >= LONG, tested, amount, gone].join();
    if (kind === shown) return;
    shown = kind;
    const held = act.contains(document.activeElement) ? [...act.children].indexOf(document.activeElement) : -1, digits = all(10);
    act.replaceChildren(...[
      () => [button('Show another', () => pick(Math.floor(Math.random() * practice.length)), { main: true })],
      () => hidden ? digits.map(d => button(d, () => guess(d), { digit: true })) : [button('Another scan', ask, { main: true })],
      () => [button(sorted ? 'Back to their own order' : 'Sort them by digit', () => { sorted = !sorted; over = null; arrange(); draw(); }, { main: !sorted })],
      () => [button(practising ? 'Pause' : learner?.steps >= LONG ? 'Practise again from the start' : learner?.steps ? 'Go on' : 'Practise', practise, { main: !(learner?.steps >= LONG) })],
      () => tested ? [] : [button('Give it the test', () => { tested = true; mark(test, practice.length); picked = [...marks].find(([id, read]) => id >= practice.length && read !== scans[id].digit)[0]; arrange(); draw(); }, { main: true })],
      () => AMOUNTS.map(n => button(n === 1000 ? '1,000 scans' : n, () => few(n), { on: n === amount })),
      () => [Object.assign(document.createElement('span'), { textContent: 'Leave out every' }), ...digits.map(d => button(d, () => leaveOut(d), { digit: true, on: d === gone }))],
    ][step]());
    if (held >= 0) (act.children[Math.min(held, act.children.length - 1)] ?? byId('stepon')).focus();
    byId('stepback').disabled = step === 0;
    say('stepon', step === PARTS.length - 1 ? 'Train your own' : 'Next');
    for (const [i, it] of [...byId('chapters').children].entries()) { const at = it.firstChild; if (i === step) at.setAttribute('aria-current', 'step'); else at.removeAttribute('aria-current'); }
    const done = [looked, asked > 0, sorted, learner?.steps >= LONG, tested, tries.size > 1, lack !== null][step];
    byId('stepon').classList.toggle('main', done);
  }

  function pick(id) {
    picked = id;
    if (step === 0) looked = true;
    if (step === 1) hidden = true;
    if (step === 2 && sorted) over = scans[id].digit;
    shown = '';
    draw();
  }
  let turn = 0;
  const QUIZ = [41, 12, 285, 133, 760, 611, 349, 508, 24, 96, 872]; // scans to read, and after them any
  const ask = () => pick(QUIZ[++turn] ?? Math.floor(Math.random() * practice.length));
  function guess(digit) {
    hidden = false;
    asked++;
    if (digit === scans[picked].digit) hits++;
    draw();
  }
  const mark = (its, first) => { learner.answers(its).forEach((read, i) => marks.set(first + i, read)); };
  const fresh = () => { learner = new DigitLearner({ scans: practice, seed: SEED }); };
  function practise() {
    if (practising) practising = false;
    else {
      if (learner.steps >= LONG) fresh();
      if (still()) { while (learner.steps < LONG) learner.step(RATE); } else { practising = true; owed = 1; }
      mark(practice, 0);
      wake();
    }
    draw();
  }
  function few(n) {
    amount = n;
    const its = practice.slice(0, n), it = practised(its);
    tries.set(n, { known: right(it, its) / n, fresh: right(it, test) / test.length });
    marks = new Map(it.answers([...its, ...test]).map((read, i) => [i < n ? i : practice.length + i - n, read]));
    if (picked >= n && picked < practice.length) picked = practice.length;
    arrange();
    draw();
  }
  function leaveOut(digit) {
    gone = digit;
    lack = without(digit, practice, test);
    marks = new Map();
    let i = 0;
    test.forEach((it, k) => { if (it.digit === digit) marks.set(practice.length + k, lack.answers[i++]); });
    picked = [...marks].find(([, read]) => read === lack.most)[0];
    arrange();
    draw();
  }

  // ---- from part to part ----

  function go(to) {
    step = Number.isInteger(to) ? Math.max(0, Math.min(PARTS.length - 1, to)) : 0;
    practising = false;
    over = null;
    marks = new Map();
    if (step < 4 && picked >= practice.length) picked = 7;
    if (step === 1) { hidden = true; picked = QUIZ[turn] ?? picked; }
    if (step === 3) { if (!learner) fresh(); mark(practice, 0); }
    if (step === 4) {
      if (!learner) fresh();
      while (learner.steps < LONG) learner.step(RATE); // whoever came straight here
      mark(practice, 0);
      if (tested) mark(test, practice.length);
    }
    if (step === 5 && amount) { few(amount); return; }
    if (step === 6 && lack) { leaveOut(gone); return; }
    shown = '';
    arrange();
    draw();
  }
  /** Brings the first words into sight, where they aren't: on a phone the list of parts is far below them. */
  function toTop() {
    const { top } = byId('lesson').getBoundingClientRect();
    if (top < 0 || top > innerHeight / 2) byId('lesson').scrollIntoView({ block: 'start', behavior: still() ? 'auto' : 'smooth' });
  }
  function turnPage(by) {
    if (step + by >= PARTS.length) { leave(); return; }
    go(step + by);
    byId('topic').focus({ preventScroll: true });
    toTop();
  }
  byId('stepback').onclick = () => turnPage(-1);
  byId('stepon').onclick = () => turnPage(1);
  byId('chapters').replaceChildren(...PARTS.map(({ name }, i) => {
    const it = document.createElement('li');
    it.append(button(`${i + 1}. ${name}`, () => { go(i); toTop(); }));
    return it;
  }));

  walls.addEventListener('click', event => {
    const r = walls.getBoundingClientRect(), x = event.clientX - r.left, y = event.clientY - r.top;
    for (const [id, at] of layout?.place ?? []) if (x >= at[0] && x < at[0] + layout.size && y >= at[1] && y < at[1] + layout.size) { pick(id); return; }
  });
  walls.addEventListener('keydown', event => {
    const by = { ArrowLeft: -1, ArrowRight: 1, ArrowUp: -layout?.wide, ArrowDown: layout?.wide }[event.key];
    if (!by || event.ctrlKey || event.metaKey || event.altKey) return;
    const ids = [...layout.place.keys()], to = ids[ids.indexOf(picked) + by];
    if (to !== undefined) pick(to);
    event.preventDefault();
    event.stopPropagation();
  });

  // ---- time ----

  function wake() { if (!frame && (moved < 1 || practising)) { last = performance.now(); frame = requestAnimationFrame(tick); } }
  function tick(at) {
    frame = 0;
    const passed = Math.min(0.1, Math.max(0, (at - last) / 1000));
    last = at;
    if (moved < 1) { moved = Math.min(1, moved + passed / 0.9); if (moved >= 1) from = null; }
    if (practising) {
      for (owed += passed * PACE; owed >= 1 && learner.steps < LONG; owed--) learner.step(RATE);
      mark(practice, 0);
      if (learner.steps >= LONG) practising = false;
    }
    draw();
    if (moved < 1 || practising) { last = at; frame = requestAnimationFrame(tick); }
  }

  function draw() {
    if (!scans || !byId('lesson').clientWidth) return;
    words();
    buttons();
    drawWall();
    drawBig();
    drawSizes();
  }
  new ResizeObserver(() => draw()).observe(byId('lesson'));

  return {
    draw, go, toTop,
    get step() { return step; },
    begin(its, first) { scans = its; practice = its.slice(0, first); test = its.slice(first); },
    rest() { practising = false; shown = ''; },
  };
}
