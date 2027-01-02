// Builds the site into OUT:
//
//     node tools/site.mjs OUT
//
// It needs git, and pandoc for the documentation, which tools/docs.mjs writes.
// tools/pages/ has the pages that the kits share, and tools/pages/site.mjs says what a lab's folder in labs/ holds. The labs'
// pictures, still and moving, and the film beside the name are on the branch assets-only, at the commit in assets-only.lock. The film is
// temporary, until MathKit has one of its own.

import { execFileSync } from 'node:child_process';
import { cpSync, readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { writeDocs } from './docs.mjs';
import { take } from './pages/assets.mjs';
import { lasting } from './pages/lasting.mjs';
import { labsOf, write as build } from './pages/site.mjs';

export const KIT = 'MathKit';
export const root = fileURLToPath(new URL('../', import.meta.url));
const REPO = `https://github.com/TonyXTYan/${KIT}`;
const CODE = `${REPO}/blob/main/`;
const FILM = {
  film: 'media/intro-960.mp4',
  still: 'media/intro-960.webp',
  label: 'A cube turning about its long diagonal, without sound. After each third of a turn its three axes, red, green and blue, have changed places and the cube looks as it did.',
};

/** Fetches the commit in assets-only.lock where this clone hasn't it. take() would fetch it with --depth=1, which marks the whole clone as shallow, and then the labs lose their dates. */
function assets() {
  const commit = readFileSync(join(root, 'assets-only.lock'), 'utf8').trim(), git = (...what) => execFileSync('git', ['-C', root, ...what], { stdio: ['ignore', 'pipe', 'pipe'] });
  if (!/^[0-9a-f]{40}$/.test(commit)) return; // take() says what is wrong with it
  try { git('cat-file', '-e', `${commit}^{commit}`); } catch { git('fetch', '--quiet', '--no-tags', 'origin', commit); }
}

/** Puts the picture of each lab where the pages look for it, labs/<name>/picture.webp, which git ignores. A clone needs the network for it once. */
export function pictures() {
  assets();
  take({ root, out: root, files: labsOf(KIT, root).map(name => [`media/labs/${name}.webp`, `labs/${name}/picture.webp`]) });
}

/** Puts a clip over the still of each lab's card on the front page, and a button that pauses them all, as the other kits have them. */
function moving(out, names) {
  const at = join(out, 'index.html');
  let page = readFileSync(at, 'utf8');
  const put = (after, more) => {
    if (page.split(after).length !== 2) throw new Error(`the front page has no single ${after}`);
    page = page.replace(after, () => more(after));
  };
  for (const name of names) {
    const still = page.match(new RegExp(`<img src="lab/${name}/picture\\.webp"[^>]*>`))?.[0] ?? `picture of ${name}`;
    put(still, it => `${it}<video src="lab/${name}/picture.mp4" width="960" height="600" muted loop playsinline preload="none" tabindex="-1" aria-hidden="true"></video>`);
  }
  put('<figure id="intro">', it => `<button class="motion" type="button" hidden>Pause the pictures</button>\n${it}`);
  put('</body>', it => `<script>\n${readFileSync(new URL('cards.js', import.meta.url), 'utf8')}</script>\n${it}`);
  writeFileSync(at, page);
}

/** Leads the pages to the documentation on the site and not to its source on GitHub, where the shared pages send them. */
function inside(out, names) {
  const pages = writeDocs({ kit: KIT, root, out, repo: REPO, labs: names });
  for (const [file, up] of [['index.html', ''], ...names.map(name => [`lab/${name}/index.html`, '../../'])]) {
    const at = join(out, file);
    writeFileSync(at, readFileSync(at, 'utf8').replaceAll(`href="${REPO}/tree/main/docs"`, `href="${up}docs/"`)
      .replace(new RegExp(`href="${CODE}docs/([\\w-]+)\\.md(#[^"]*)?"`, 'g'), (it, name, part = '') => pages.includes(name) ? `href="${up}docs/${name}.html${part}"` : it));
  }
}

export function write(out) {
  pictures();
  const names = build({ kit: KIT, root, out, film: FILM, code: CODE, links: [[`${REPO}/tree/main/docs`, 'Documentation'], [`${CODE}docs/subjects.md`, 'Subjects'], [REPO, 'Code']] });
  if (names.length) cpSync(join(root, 'data'), join(out, 'data'), { recursive: true }); // what the labs fetch: weights and scans
  if (names.length) moving(out, names);
  inside(out, names);
  take({ root, out, files: [[FILM.film], [FILM.still], ...names.map(name => [`media/labs/${name}.mp4`, `lab/${name}/picture.mp4`])] });
  return names;
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (!process.argv[2]) throw new Error('usage: node tools/site.mjs OUT');
  const names = write(resolve(process.argv[2]));
  lasting(resolve(process.argv[2])); // the last step: a visitor fetches each picture and clip once
  console.log(`${KIT}: ${names.length ? `${names.length} lab${names.length > 1 ? 's' : ''}` : 'no labs yet'}, written to ${process.argv[2]}`);
}
