// The tutorial: its chapters, the way from one part to the next, and the words and buttons around each picture. What a part shows is in the file of its chapter.
import { PARTS as SET } from './lessons.js';
import { PARTS as NEURON, neuron } from './neuron.js';
import { PARTS as BETWEEN, between } from './between.js';
import { PARTS as LEARNING, learning } from './learning.js';
import { training } from './training.js';
import { brushes, picture } from './scene.js';

export const CHAPTERS = [
  { name: 'The training set', parts: SET, page: training },
  { name: 'Inside one neuron', parts: NEURON, page: neuron },
  { name: 'The hidden layer', parts: BETWEEN, page: between },
  { name: 'How one step works', parts: LEARNING, page: learning },
];

const byId = id => document.getElementById(id);
const say = (id, text) => { const it = byId(id); if (it.textContent !== text) it.textContent = text; };

const button = (text, press, { main = false, digit = false, on } = {}) => {
  const it = Object.assign(document.createElement('button'), { type: 'button', textContent: text, onclick: press });
  it.classList.toggle('main', main);
  it.classList.toggle('digit', digit);
  if (on !== undefined) it.setAttribute('aria-pressed', on);
  return it;
};
/** A slider with its name and its value. `get` gives the number, `show` says it. It stays while it is pulled, and `sync` brings it up to date. */
const slider = (name, { min, max, step, get, set, show }) => {
  const it = Object.assign(document.createElement('div'), { className: 'pull', innerHTML: '<span></span><output></output><input type="range">' }), [title, out, range] = it.children;
  title.textContent = name;
  range.setAttribute('aria-label', name); // a label around it all would name the output instead, which comes first
  Object.assign(range, { min, max, step, oninput: () => set(range.valueAsNumber) });
  it.sync = () => { if (range.valueAsNumber !== get()) range.value = get(); out.value = show(get()); range.setAttribute('aria-valuetext', out.value); };
  return it;
};
const words = text => Object.assign(document.createElement('span'), { textContent: text });

/** `sheet`, `grey`, `signed`, `still` and `colour` are the lab's own, and `leave` opens its Learn. */
export function tutorial({ sheet, grey, signed, still, colour, leave }) {
  const act = byId('act'), scene = byId('scene'), brush = brushes({ grey, signed, colour }), paint = picture(scene, { sheet, colour }, brush);
  let tools = null, chapter = 0, step = 0, frame = 0, last = 0, shown = '', moving = false;
  const pages = [];
  /** The pages of the chapters are made when somebody first opens them. */
  const page = () => pages[chapter] ??= CHAPTERS[chapter].page(tools);

  function buttons() {
    const its = page(), kind = [chapter, step, its.kind()].join();
    if (kind !== shown) {
      shown = kind;
      const held = act.contains(document.activeElement) ? [...act.children].findIndex(it => it.contains(document.activeElement)) : -1;
      act.replaceChildren(...its.controls());
      const at = held < 0 ? null : act.children[Math.min(held, act.children.length - 1)];
      if (held >= 0) (at?.querySelector('input') ?? (at?.matches('button') ? at : act.querySelector('button')) ?? byId('stepon')).focus();
      const { parts } = CHAPTERS[chapter], end = step === parts.length - 1;
      byId('stepback').disabled = chapter === 0 && step === 0;
      say('stepon', !end ? 'Next' : chapter === CHAPTERS.length - 1 ? 'Train your own' : 'Next chapter');
      say('where', `Chapter ${chapter + 1}, part ${step + 1} of ${parts.length}`);
      say('topic', parts[step].name);
      say('telling', parts[step].tells);
      contents();
    }
    for (const it of act.children) it.sync?.();
    byId('stepon').classList.toggle('main', Boolean(its.done()));
  }
  let listed = -1;
  function contents() {
    if (listed !== chapter) {
      listed = chapter;
      byId('chapters').replaceChildren(...CHAPTERS.map(({ name, parts }, i) => {
        const it = document.createElement('li');
        it.append(button(`${i + 1}. ${name}`, () => { if (i !== chapter) go(0, i); toTop(); byId('chapters').children[i].firstChild.focus({ preventScroll: true }); }));
        if (i === chapter) {
          it.firstChild.setAttribute('aria-current', 'true');
          const list = document.createElement('ol');
          list.append(...parts.map((part, k) => { const li = document.createElement('li'); li.append(button(part.name, () => { go(k, i); toTop(); })); return li; }));
          it.append(list);
        }
        return it;
      }));
    }
    [...byId('chapters').querySelectorAll(':scope ol button')].forEach((it, i) => { if (i === step) it.setAttribute('aria-current', 'step'); else it.removeAttribute('aria-current'); });
  }

  function go(to, next = chapter) {
    if (tools) pages[chapter]?.rest();
    moving = false;
    chapter = Number.isInteger(next) ? Math.max(0, Math.min(CHAPTERS.length - 1, next)) : 0;
    step = Number.isInteger(to) ? Math.max(0, Math.min(CHAPTERS[chapter].parts.length - 1, to)) : 0;
    shown = '';
    byId('board').hidden = chapter > 0;
    scene.hidden = chapter === 0;
    page().go(step);
    draw();
  }
  /** Brings the first words into sight, where they aren't: on a phone the list of parts is far below them. */
  function toTop() {
    const { top } = byId('lesson').getBoundingClientRect();
    if (top < 0 || top > innerHeight / 2) byId('lesson').scrollIntoView({ block: 'start', behavior: still() ? 'auto' : 'smooth' });
  }
  function turnPage(by) {
    const to = step + by, { length } = CHAPTERS[chapter].parts;
    if (to >= length && chapter === CHAPTERS.length - 1) { leave(); return; }
    if (to >= length) go(0, chapter + 1);
    else if (to < 0) go(CHAPTERS[chapter - 1].parts.length - 1, chapter - 1);
    else go(to);
    byId('topic').focus({ preventScroll: true });
    toTop();
  }
  byId('stepback').onclick = () => turnPage(-1);
  byId('stepon').onclick = () => turnPage(1);
  scene.addEventListener('keydown', event => {
    if (event.ctrlKey || event.metaKey || event.altKey || !page().key?.(event.key)) return;
    event.preventDefault();
    event.stopPropagation();
  });

  function wake() { if (!frame) { last = performance.now(); frame = requestAnimationFrame(tick); } }
  function tick(at) {
    frame = 0;
    moving = page().tick(Math.min(0.1, Math.max(0, (at - last) / 1000)));
    draw();
    if (moving) { last = at; frame = requestAnimationFrame(tick); }
  }

  function draw() {
    if (!tools || !byId('lesson').clientWidth) return;
    const its = page();
    buttons();
    if (its.draw) its.draw();
    else {
      paint(its.boxes());
      const keys = its.keys?.();
      scene.setAttribute('role', keys ? 'application' : 'img');
      if (keys) scene.tabIndex = 0; else scene.removeAttribute('tabindex');
      scene.setAttribute('aria-label', [its.seen(), keys].filter(Boolean).join('. '));
    }
    byId('came').setAttribute('aria-live', moving ? 'off' : 'polite'); // a screen reader hears what came of it, and not every step on the way
    say('came', its.came());
  }
  new ResizeObserver(() => draw()).observe(byId('lesson'));

  return {
    draw, go, toTop,
    get step() { return step; },
    get chapter() { return chapter; },
    begin(scans, first) { tools = { scans, practice: scans.slice(0, first), test: scans.slice(first), sheet, grey, still, colour, wake, draw, button, slider, words, brush }; },
    rest() { pages[chapter]?.rest(); moving = false; shown = ''; },
  };
}
