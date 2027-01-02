// A page without a browser, for the tests: as much of a document as the digit lab asks for. It has no layout: every element is 300 by 300, and a canvas draws nothing.
// What a test learns from it is whether the lab does the right thing after a press, not how that looks.
import { readFileSync } from 'node:fs';

const ROOT = new URL('../../', import.meta.url);
const EMPTY = new Set(['input', 'br', 'img']); // tags that are never closed
const pen = () => new Proxy({}, {
  get: (its, key) => its[key] ?? (key === 'getImageData' ? () => ({ data: [100, 100, 100, 255] }) : key === 'createImageData' ? (w, h) => ({ data: new Uint8ClampedArray(4 * w * h) }) : () => {}),
  set: (its, key, value) => { its[key] = value; return true; },
});
const heard = {}; // what listens on the window
const hear = (all, name, run) => { (all[name] ??= []).push(run); };

class Element {
  constructor(tag) {
    Object.assign(this, { tag, its: {}, children: [], parentElement: null, before: {}, after: {}, words: '', style: { setProperty(name, value) { this[name] = value; } } });
    const { its } = this, names = () => (its.class ?? '').split(/\s+/).filter(Boolean);
    this.classList = { contains: name => names().includes(name), toggle: (name, on = !names().includes(name)) => { its.class = [...names().filter(it => it !== name), ...(on ? [name] : [])].join(' '); } };
    this.dataset = new Proxy({}, { get: (_, key) => its[`data-${key}`], set: (_, key, value) => { its[`data-${key}`] = String(value); return true; } });
  }
  setAttribute(name, value) { this.its[name] = String(value); }
  getAttribute(name) { return this.its[name] ?? null; }
  removeAttribute(name) { delete this.its[name]; }
  get id() { return this.its.id; }
  set id(to) { this.its.id = to; }
  get className() { return this.its.class; }
  set className(to) { this.its.class = to; }
  get hidden() { return 'hidden' in this.its; }
  set hidden(on) { if (on) this.its.hidden = ''; else delete this.its.hidden; }
  get disabled() { return 'disabled' in this.its; }
  set disabled(on) { if (on) this.its.disabled = ''; else delete this.its.disabled; }
  get textContent() { return this.children.length ? this.children.map(it => it.textContent).join('') : this.words; }
  set textContent(text) { this.children = []; this.words = String(text); }
  set innerHTML(html) { this.textContent = ''; build(html, this); }
  get value() { return this.held ?? this.its.value ?? ''; }
  set value(to) {
    const get = (name, other) => Number(this[name] ?? this.its[name] ?? other), low = get('min', 0), high = get('max', 100), step = get('step', 1);
    this.held = (this.type ?? this.its.type) === 'range' ? String(Number((low + Math.round((Math.max(low, Math.min(high, Number(to))) - low) / step) * step).toFixed(6))) : String(to);
  }
  get valueAsNumber() { return Number(this.value); }
  get firstChild() { return this.children[0]; }
  append(...all) { for (const it of all) { it.parentElement = this; this.children.push(it); } }
  replaceChildren(...all) { this.children = []; this.append(...all); }
  contains(it) { for (; it; it = it.parentElement) if (it === this) return true; return false; }
  addEventListener(name, run, first) { hear(first === true ? this.before : this.after, name, run); }
  get line() { const all = []; for (let it = this; it; it = it.parentElement) all.push(it); return all; }
  /** An event goes down to the element past those that listen first, and then back up, unless somebody stops it. */
  fire(type, more = {}) {
    let over = false;
    const event = { type, target: this, button: 0, preventDefault() {}, stopPropagation() { over = true; }, ...more };
    for (const it of [...this.line].reverse()) { for (const run of it.before[type] ?? []) run(event); if (over) return; }
    for (const it of this.line) { for (const run of it.after[type] ?? []) run(event); it[`on${type}`]?.(event); if (over) return; }
    for (const run of heard[type] ?? []) run(event);
  }
  click() { if (!this.disabled) this.fire('click'); }
  focus() { document.activeElement = this; }
  scrollIntoView() {}
  setPointerCapture() {}
  get clientWidth() { return 300; }
  get clientHeight() { return 300; }
  get offsetWidth() { return 100; }
  get offsetHeight() { return 50; }
  getBoundingClientRect() { return { left: 0, top: 0, width: 300, height: 300, right: 300, bottom: 300 }; }
  getContext() { return this.drawn ??= pen(); }
  /** Names, ids, classes and attributes, one inside another. Nothing else of CSS. */
  matches(text) {
    return text.split(',').some(one => {
      const parts = one.trim().split(/\s+/);
      if (/[>:]/.test(one) || !simple(this, parts.pop())) return false;
      for (const it of this.line.slice(1)) if (parts.length && simple(it, parts.at(-1))) parts.pop();
      return !parts.length;
    });
  }
  closest(text) { return this.line.find(it => it.matches(text)) ?? null; }
  querySelectorAll(text) { return this.children.flatMap(it => [...(it.matches(text.replace(':scope ', '')) ? [it] : []), ...it.querySelectorAll(text)]); }
  querySelector(text) { return this.querySelectorAll(text)[0] ?? null; }
}
const simple = (it, text) => text.match(/^[a-z0-9]+|[.#][\w-]+|\[[^\]]+\]/gi).every(part => {
  if (part[0] === '.') return it.classList.contains(part.slice(1));
  if (part[0] === '#') return it.id === part.slice(1);
  if (part[0] !== '[') return it.tag === part;
  const [name, value] = part.slice(1, -1).split('=');
  return name in it.its && (value === undefined || it.its[name] === value.replaceAll('"', ''));
});
function build(html, root) {
  const open = [root];
  for (const [, end, tag, its, text] of html.replace(/<style>[\s\S]*?<\/style>/g, '').matchAll(/<(\/)?([a-z0-9]+)((?:\s+[\w-]+(?:="[^"]*")?)*)\s*>|([^<]+)/gi)) {
    if (end) { open.pop(); continue; }
    if (!tag && !text.trim()) continue;
    const it = new Element(tag ?? 'text');
    if (!tag) it.words = text;
    for (const [, name, value = ''] of (its ?? '').matchAll(/([\w-]+)(?:="([^"]*)")?/g)) it.its[name] = value;
    open.at(-1).append(it);
    if (tag && !EMPTY.has(tag)) open.push(it);
  }
}

let opened = 0;
/** Opens the lab as a browser does. `less` is the wish for less motion, and with `wait` the files of numbers only come when somebody calls `arrive`. */
export async function open(search = '', { less = false, wait = false } = {}) {
  for (const name of Object.keys(heard)) delete heard[name];
  const document = new Element('document'), frames = new Map(), watchers = [];
  let time = 0, count = 0, arrive = () => {};
  Object.assign(document, { documentElement: new Element('html'), hidden: false, activeElement: null, createElement: tag => new Element(tag), getElementById: id => document.querySelector(`#${id}`) });
  build(readFileSync(new URL('labs/digits/lab.html', ROOT), 'utf8'), document);
  const files = wait ? new Promise(go => { arrive = go; }) : Promise.resolve();
  const world = {
    document, location: { search }, devicePixelRatio: 1, innerWidth: 1000, innerHeight: 800,
    getComputedStyle: () => ({ getPropertyValue: () => '#123' }),
    matchMedia: query => ({ matches: query.includes('reduced-motion') && less, addEventListener() {} }),
    MutationObserver: class { constructor(run) { watchers.push(run); } observe() {} },
    ResizeObserver: class { observe() {} },
    ImageData: class { constructor(w, h) { this.data = new Uint8ClampedArray(4 * w * h); } },
    requestAnimationFrame: run => { frames.set(++count, run); return count; },
    cancelAnimationFrame: id => frames.delete(id),
    addEventListener: (name, run) => hear(heard, name, run),
    dispatchEvent: event => { for (const run of heard[event.type] ?? []) run(event); },
    CustomEvent: class { constructor(type, { detail }) { Object.assign(this, { type, detail }); } },
    fetch: async url => { await files; return { ok: true, text: async () => readFileSync(url, 'utf8') }; },
  };
  for (const [name, value] of Object.entries(world)) Object.defineProperty(globalThis, name, { value, configurable: true, writable: true });
  const ready = new Promise(done => hear(heard, 'lab-ready', event => done(event.detail)));
  await import(new URL(`labs/digits/lab.js?${++opened}`, ROOT));
  if (!wait) await ready;
  const byId = id => document.getElementById(id), demo = document.querySelector('.demo');
  return {
    byId, demo, ready, arrive, document,
    text: id => byId(id).textContent,
    tab: name => demo.querySelectorAll('.tabs [data-mode]').find(it => it.dataset.mode === name),
    button: (words, root = demo) => root.querySelectorAll('button').find(it => it.textContent.includes(words)),
    slide(id, value, event = 'input') { const it = typeof id === 'string' ? byId(id) : id; it.value = value; it.fire(event); },
    /** A stroke of the pen through these points of the pad, from 0 to 1. */
    stroke(...points) {
      const at = ([x, y]) => ({ clientX: 300 * x, clientY: 300 * y, pointerId: 1, pointerType: 'mouse', buttons: 1 });
      byId('pad').fire('pointerdown', at(points[0]));
      for (const point of points.slice(1)) byId('pad').fire('pointermove', at(point));
      byId('pad').fire('pointerup', at(points.at(-1)));
    },
    /** Lets so many seconds go by, in frames of a sixtieth, or until `enough`. */
    pass(seconds, enough = () => false) {
      for (let n = 0; n < seconds * 60 && !enough(); n++) {
        const all = [...frames.values()];
        frames.clear();
        time = Math.max(time + 1000 / 60, performance.now());
        for (const run of all) run(time);
      }
    },
    /** The site's own menu sets less motion. */
    calm() { document.documentElement.dataset.motion = 'less'; for (const run of watchers) run(); },
    moving: () => frames.size > 0,
  };
}
