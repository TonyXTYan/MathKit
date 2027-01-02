import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import test from 'node:test';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { held, kept } from '../tools/pages/kept.mjs';
import { astray, changed } from '../tools/pages/take.mjs';
import { wrong } from '../tools/pages/site.mjs';
import { areaOf, faults, guides, html } from '../tools/docs.mjs';
import { KIT, pictures, root, write } from '../tools/site.mjs';

test('the shared pages are as they were taken, and the README opens with the words of the front page', () => {
  assert.deepEqual(changed(), []);
  assert.equal(astray(), undefined);
});

test('every lab has its files and an entry in the shared list, and every entry has a lab', () => {
  pictures();
  assert.deepEqual(wrong(KIT, root), []);
});

let pandoc = true;
try { execFileSync('pandoc', ['--version'], { stdio: 'ignore' }); } catch { pandoc = Boolean(process.env.CI); } // where pull requests are tested it has to be there

test('the site is built, with a page for each lab', { skip: !pandoc && 'needs pandoc' }, () => {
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

test('every guide is a page of the site, and every link inside the site leads somewhere', { skip: !pandoc && 'needs pandoc' }, () => {
  const out = mkdtempSync(join(tmpdir(), 'site-'));
  try {
    const labs = write(out).map(name => `lab/${name}/index.html`), docs = ['index', 'subjects', ...guides(root).map(it => it.name)].map(name => `docs/${name}.html`);
    const text = Object.fromEntries(['index.html', ...labs, ...docs].map(file => [file, readFileSync(join(out, file), 'utf8')]));
    for (const [file, page] of Object.entries(text)) {
      assert.doesNotMatch(page, /github\.com\/TonyXTYan\/MathKit\/(tree|blob)\/main\/docs(\/(?!contributing)[\w-]+\.md)?"(?!>This page)/, file); // the documentation is here
      assert.doesNotMatch(page, /(?:href|src)=""/, file);
      for (const [, to] of page.matchAll(/(?:href|src)="([^"]+)"/g)) {
        if (/^(https?:|data:|mailto:)/.test(to)) continue;
        const { pathname, hash } = new URL(to, `https://kit/${file}`), at = pathname.slice(1) + (pathname.endsWith('/') ? 'index.html' : '');
        assert.ok(existsSync(join(out, at)), `${file} leads to ${to}`);
        if (hash && text[at]) assert.ok(text[at].includes(`id="${decodeURIComponent(hash.slice(1))}"`), `${file} leads to ${to}`);
      }
    }
    for (const name of docs) assert.equal(text[name].match(/<h1/g)?.length, 1, name);
    for (const { name, title } of guides(root)) assert.ok(text['docs/index.html'].includes(`<a href="${name}.html">${title}</a>`), name);
  } finally {
    rmSync(out, { recursive: true });
  }
});

test('formulas in LaTeX become mathematics, in a line and in a block', { skip: !pandoc && 'needs pandoc' }, () => {
  const page = html('Euler has $e^{i\\pi} = -1$, and `$Failed` is code.\n\n```math\n\\int_0^1 x\\,dx = \\tfrac12\n```\n\n```js\nconst a = 1;\n```\n');
  assert.equal(page.match(/<math /g).length, 2);
  assert.match(page, /<math display="block"/);
  const odd = html('- in a list\n\n  ```math\n  a\n  ```\n\n> ```math\n> b\n> ```\n\n```math\nc\n\n+ d\n```\n');
  for (const it of [odd, html('```math\r\na\r\n```\r\n\r\n```math\r\nb\r\n```\r\n\r\n```math\r\nc\r\n```\r\n')]) {
    assert.equal(it.match(/<math display="block"/g)?.length, 3);
    assert.doesNotMatch(it, /<pre/);
  }
  assert.match(page, /<code>\$Failed<\/code>/);
  assert.match(page, /<pre class="js">/);
});

test('a formula that GitHub would show wrongly is found', { skip: !pandoc && 'needs pandoc' }, () => {
  assert.deepEqual(faults('Take $k_1$, ($h k_1$) and $\\lvert x_i\\rvert$, not `$Failed`.\n\n```math\n\\begin{aligned}\na &= b\n\\\\ c &= d\\,e\n\\end{aligned}\n```\n\n```sh\necho $A$B\n```\n\n$$\na_1 = b\n$$\n\n    echo $A$B\n    echo $C\n\n```sh\r\necho $D$E\r\n```\r\n'), []);
  for (const wrong of ['$a\\,b$', '$\\{a\\}$', '$(a)_1 + (b)_2$', '$a * b * c$', '$n$th', '2$n$', '($f(x)$)', '$a +\nb$', '$ a$', '$$a\\,b$$', '- one\n\n  ```math\n  a\n  ```', '- ```math\n  a\n  ```', '> ```math\n> a\n> ```',
    '```math\na \\\\\nb\n```', '```math\r\na \\\\\r\nb\r\n```\r\n', '```math\na\n````\n\nNow $b\\,c$.\n\n```js\nd\n```', '| a |\n| --- |\n| $b\\,c$ |'])
    assert.ok(faults(`${wrong}\n`).length, wrong);
});

test('a guide stands under its subject in the map', () => {
  const areas = Object.keys(JSON.parse(readFileSync(join(root, 'kit.json'), 'utf8')).areas);
  assert.deepEqual(['Numerical analysis', 'Harmonic analysis', 'Logic', 'Number theory, linear algebra', 'Cookery'].map(it => areaOf(it, areas)),
    ['Numerical analysis', 'Analysis', 'Combinatorics, order and logic', 'Algebra and number theory', 'More guides']);
  assert.equal(guides(root).find(it => it.name === 'elliptic').area, 'Special functions');
});

test('taking the pictures leaves a whole clone whole, so that the labs keep their dates', () => {
  const at = mkdtempSync(join(tmpdir(), 'clone-')), git = (...what) => execFileSync('git', what, { encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] }).trim();
  const [from, clone] = [join(at, 'from'), join(at, 'clone')], as = ['-C', from, '-c', 'user.name=t', '-c', 'user.email=t@t'];
  try {
    git('init', '-q', '-b', 'main', from);
    cpSync(join(root, 'tools'), join(from, 'tools'), { recursive: true });
    for (const file of ['kit.json', 'package.json']) cpSync(join(root, file), join(from, file));
    git(...as, 'checkout', '-q', '--orphan', 'assets-only');
    mkdirSync(join(from, 'media/labs'), { recursive: true });
    mkdirSync(join(from, 'labs/diffusion'), { recursive: true });
    writeFileSync(join(from, 'media/labs/diffusion.webp'), 'a picture');
    git(...as, 'add', 'media');
    git(...as, 'commit', '-q', '-m', 'one');
    git(...as, 'commit', '-q', '--allow-empty', '-m', 'two');
    writeFileSync(join(from, 'assets-only.lock'), git('-C', from, 'rev-parse', 'HEAD'));
    writeFileSync(join(from, 'labs/diffusion/lab.js'), '');
    git(...as, 'checkout', '-q', '--orphan', 'main');
    git(...as, 'rm', '-q', '-r', '--cached', 'media');
    git(...as, 'add', 'tools', 'kit.json', 'package.json', 'labs', 'assets-only.lock');
    git(...as, 'commit', '-q', '-m', 'main');
    git('clone', '-q', '--single-branch', '-b', 'main', `file://${from}`, clone);
    execFileSync(process.execPath, ['-e', `import(${JSON.stringify(pathToFileURL(join(clone, 'tools/site.mjs')).href)}).then(it => it.pictures())`], { stdio: ['ignore', 'pipe', 'pipe'] });
    assert.equal(readFileSync(join(clone, 'labs/diffusion/picture.webp'), 'utf8'), 'a picture');
    assert.equal(git('-C', clone, 'rev-parse', '--is-shallow-repository'), 'false');
  } finally {
    rmSync(at, { recursive: true });
  }
});

test('pictures and films stay on the branch assets-only', () => {
  const files = execFileSync('git', ['-C', root, 'ls-files'], { encoding: 'utf8' }).split('\n');
  assert.deepEqual(files.filter(file => /\.(avif|gif|jpe?g|mov|mp4|png|webm|webp)$/i.test(file)), []);
});

test('each lab works without a network once it was opened, with all that it needs', { skip: !pandoc && 'needs pandoc' }, async () => {
  const out = mkdtempSync(join(tmpdir(), 'site-'));
  try {
    for (const page of ['', ...write(out).map(name => `lab/${name}/`)]) {
      const site = kept(out);
      assert.deepEqual(await site.keep([page]), { kept: 1, of: 1, failed: 0 }, page);
      assert.deepEqual(await site.lost(), [], page);
    }
  } finally { rmSync(out, { recursive: true }); }
});

test('a clip plays only while it is on the screen, and the button stops them all', () => {
  for (const less of [false, true]) {
    const heard = {}, made = () => ({ on: {}, plays: false, classList: { add() {} }, addEventListener(what, f) { this.on[what] = f; }, play() { this.plays = true; return Promise.resolve(); }, pause() { this.plays = false; } });
    const clips = [made(), made()], button = made();
    const dataset = { motion: less ? 'less' : 'usual' };
    const page = { document: { documentElement: { dataset }, querySelector: () => button, querySelectorAll: () => clips }, addEventListener: (what, f) => { heard[what] = f; }, IntersectionObserver: class { constructor(f) { heard.seen = f; } observe() {} } };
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
    dataset.motion = 'less';
    heard['physics-kits-motion']();
    assert.deepEqual(clips.map(it => it.plays), [false, false], 'less motion, chosen in the menu');
  }
});

test('a visitor fetches each picture, clip and font once: the worker gives it again without the network, a clip in ranges too', { skip: !pandoc && 'needs pandoc' }, async () => {
  const out = mkdtempSync(join(tmpdir(), 'held-'));
  try {
    execFileSync(process.execPath, [fileURLToPath(new URL('../tools/site.mjs', import.meta.url)), out], { stdio: 'ignore' }); // as the workflow builds it
    const { all, wrong } = await held(out);
    assert.ok(all.some(it => it.includes('.mp4?c=')) && all.some(it => it.includes('.webp?c=')), all.join(' '));
    assert.deepEqual(wrong, []);
    const names = readdirSync(join(out, 'lab')).filter(it => existsSync(join(out, 'lab', it, 'index.html')));
    assert.deepEqual(await kept(out).keep(names.map(it => `lab/${it}/`)), { kept: names.length, of: names.length, failed: 0 });
  } finally { rmSync(out, { recursive: true }); }
});
