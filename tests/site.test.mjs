import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { existsSync, mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import test from 'node:test';
import { astray, changed } from '../tools/pages/take.mjs';
import { wrong } from '../tools/pages/site.mjs';
import { KIT, pictures, root, write } from '../tools/site.mjs';

test('the shared pages are as they were taken, and the README opens with the words of the front page', () => {
  assert.deepEqual(changed(), []);
  assert.equal(astray(), undefined);
});

test('every lab has its files and an entry in the shared list, and every entry has a lab', () => {
  pictures();
  assert.deepEqual(wrong(KIT, root), []);
});

test('the site is built, with a page for each lab', () => {
  const out = mkdtempSync(join(tmpdir(), 'site-'));
  try {
    const names = write(out);
    const front = readFileSync(join(out, 'index.html'), 'utf8');
    assert.match(front, new RegExp(`<h1>${KIT}</h1>`));
    for (const name of names) {
      assert.ok(existsSync(join(out, 'lab', name, 'picture.webp')), name);
      assert.match(front, new RegExp(`src="lab/${name}/picture\\.webp"[^>]*><video src="lab/${name}/picture\\.mp4"[^>]* muted loop playsinline preload="none"`)); // it plays without a word, and only when asked
      assert.equal(readFileSync(join(out, 'lab', name, 'picture.mp4')).toString('latin1', 4, 8), 'ftyp', name);
      assert.ok(front.includes(`href="lab/${name}/"`), name);
      assert.doesNotMatch(readFileSync(join(out, 'lab', name, 'index.html'), 'utf8'), /undefined|\[object/, name);
    }
    assert.match(front, /<button class="motion" type="button" hidden>/);
    if (!names.length) assert.match(front, /The first labs are on the way/);
  } finally {
    rmSync(out, { recursive: true });
  }
});

test('pictures and films stay on the branch assets-only', () => {
  const files = execFileSync('git', ['-C', root, 'ls-files'], { encoding: 'utf8' }).split('\n');
  assert.deepEqual(files.filter(file => /\.(avif|gif|jpe?g|mov|mp4|png|webm|webp)$/i.test(file)), []);
});

test('a clip plays only while it is on the screen, and the button stops them all', () => {
  for (const less of [false, true]) {
    const heard = {}, made = () => ({ on: {}, plays: false, classList: { add() {} }, addEventListener(what, f) { this.on[what] = f; }, play() { this.plays = true; return Promise.resolve(); }, pause() { this.plays = false; } });
    const clips = [made(), made()], button = made();
    const page = { document: { querySelector: () => button, querySelectorAll: () => clips }, matchMedia: () => ({ matches: less }), IntersectionObserver: class { constructor(f) { heard.seen = f; } observe() {} } };
    new Function(...Object.keys(page), readFileSync(new URL('../tools/cards.js', import.meta.url), 'utf8'))(...Object.values(page));
    assert.equal(button.hidden, false);
    heard.seen([{ target: clips[0], isIntersecting: true }, { target: clips[1], isIntersecting: false }]);
    assert.deepEqual(clips.map(it => it.plays), [!less, false]);
    assert.equal(button.textContent, less ? 'Play the pictures' : 'Pause the pictures');
    button.on.click();
    assert.deepEqual(clips.map(it => it.plays), [less, false]);
    if (!less) button.on.click();
    heard.seen([{ target: clips[0], isIntersecting: false }, { target: clips[1], isIntersecting: true }]);
    assert.deepEqual(clips.map(it => it.plays), [false, true]);
  }
});
