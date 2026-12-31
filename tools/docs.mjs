// The documentation of the site, OUT/docs/, from the guides in docs/. tools/site.mjs calls it.
//
// Pandoc turns each guide into HTML, with formulas in LaTeX, $…$ or ```math, as MathML. tools/pages/docs.mjs puts the look of the kits round it.
// A new guide needs no entry here: it stands under the subject that its row in docs/subjects.md has, with what that row says it is used for.

import { execFileSync } from 'node:child_process';
import { existsSync, mkdirSync, readFileSync, readdirSync, statSync, writeFileSync } from 'node:fs';
import { join, posix } from 'node:path';
import { docPage, docsCss, docsScript } from './pages/docs.mjs';

/** Guides that no row of the map leads to. */
const ROWS = {
  elliptic: { area: 'Special functions', use: 'Nonlinear pendulum periods and perimeters of ellipses' },
  oscillations: { area: 'Analysis', use: 'Lissajous figures and Fourier epicycles' },
};
const APART = ['contributing', 'subjects']; // notes for contributors stay in the repository, and the map comes first
const safe = text => text.replace(/[&<>"]/g, c => `&#${c.charCodeAt(0)};`);
/** The words of a line of Markdown. */
const plain = text => text.replace(/\[([^\]]*)\]\([^)]*\)/g, '$1').replace(/[`*]/g, '').trim();

/** The area in kit.json that a subject in the map belongs to: Harmonic analysis to Analysis, and Logic to Combinatorics, order and logic. */
export function areaOf(subject, areas) {
  const words = text => ` ${text.toLowerCase().replace(/,/g, '')} `, it = words(subject.split(',')[0].trim()), low = areas.map(words); // whole words: logic isn't in topological
  const at = [area => area === it, area => area.includes(it), area => it.endsWith(area)].map(fits => low.findIndex(fits)).find(i => i >= 0);
  return areas[at] ?? 'More guides';
}

/** The guides, in the order of their files: { name, title, area, use }. A guide in several rows of the map goes by the last. */
export function guides(root) {
  const read = file => readFileSync(join(root, file), 'utf8'), areas = Object.keys(JSON.parse(read('kit.json')).areas), rows = { ...ROWS };
  for (const line of read('docs/subjects.md').split('\n')) {
    const cells = line.split('|').slice(1, -1).map(cell => cell.trim());
    if (cells.length === 3) for (const [, name] of line.matchAll(/\]\(([\w-]+)\.md(?:#[^)]*)?\)/g)) rows[name] = { area: areaOf(cells[1], areas), use: plain(cells[2]) };
  }
  return readdirSync(join(root, 'docs')).filter(file => file.endsWith('.md')).map(file => file.slice(0, -3)).filter(name => !APART.includes(name))
    .map(name => ({ name, title: plain(/^# (.+)$/m.exec(read(`docs/${name}.md`))?.[1] ?? name), area: 'More guides', use: '', ...rows[name] }));
}

const pandoc = (input, ...more) => execFileSync('pandoc', ['--fail-if-warnings', ...more], { encoding: 'utf8', input });

let reader;
/** Pandoc's tree of a guide, with a math block as code whatever the version, since 3.1.12 and later would read it as a formula. */
const treeOf = markdown => {
  reader ??= 'gfm+tex_math_dollars-raw_html' + (/tex_math_gfm/.test(pandoc('', '--list-extensions=gfm')) ? '-tex_math_gfm' : '');
  return JSON.parse(pandoc(markdown, `--from=${reader}`, '--to=json'));
};
const isMaths = it => it?.t === 'CodeBlock' && it.c[0][1][0] === 'math';

/** A guide in HTML. A math block becomes a formula wherever it stands. */
export const html = markdown => pandoc(JSON.stringify(treeOf(markdown), (_, it) => isMaths(it) ? { t: 'Para', c: [{ t: 'Math', c: [{ t: 'DisplayMath' }, it.c[1]] }] } : it),
  '--from=json', '--to=html5', '--mathml', '--wrap=none', '--no-highlight');

/** The formulas of a guide that GitHub would show wrongly, though the site shows them right. QMKit found the rules by looking. In $…$ its Markdown comes
 * first: it takes the backslash from \, and \{, and reads _ after a bracket, or two *, as slanted words. A letter or a digit that touches a dollar, or a second
 * bracket behind one, hides the formula. A math block in a list or a quote stays code, and one with \\ at the end of a line gets another backslash.
 * Two dollars left in the words are a formula that neither shows. */
export function faults(markdown) {
  const found = [];
  const walk = (it, inside) => {
    if (Array.isArray(it)) {
      const words = it.map(one => one?.t === 'Str' ? one.c : ' ').join('');
      if (/\$[^]*\$/.test(words)) found.push(words);
      return it.forEach((one, i) => {
        if (one?.t === 'Math') {
          const [{ t: kind }, maths] = one.c, line = kind === 'InlineMath', sign = line ? '$' : '$$', before = it[i - 1]?.t === 'Str' ? it[i - 1].c : '', after = it[i + 1]?.t === 'Str' ? it[i + 1].c : '';
          if (/\\[^A-Za-z\s]|[^\p{L}\p{N}\s\\]_|\*[^]*\*/u.test(maths) || /[\p{L}\p{N}]$/u.test(before) || /^[\p{L}\p{N}]/u.test(after)
            || (line && (maths.includes('\n') || (maths.endsWith(')') && after.startsWith(')'))))) found.push(sign + maths + sign);
        }
        walk(one, inside);
      });
    }
    if (isMaths(it) && (inside || /\\\\ *$/m.test(it.c[1]))) found.push(it.c[1]);
    if (it?.t && it.t !== 'Math' && typeof it.c === 'object') walk(it.c, inside || ['BulletList', 'OrderedList', 'BlockQuote'].includes(it.t));
  };
  walk(treeOf(markdown).blocks, false);
  return found;
}

/** Writes OUT/docs/ and gives the names of its pages. `repo` is the address of the code, and `labs` are the names of the labs that the site has. */
export function writeDocs({ kit, root, out, repo, labs }) {
  const all = guides(root), pages = [...all.map(it => it.name), 'subjects'];
  /** Where a link of a guide leads on the site: to another page, to a lab, or to the file on GitHub. */
  const lead = (from, to) => {
    if (/^(https?:|mailto:|#)/.test(to)) return to;
    const [path, part] = to.split('#'), file = posix.join('docs', path).replace(/\/$/, ''), end = part ? `#${part}` : '';
    if (file.startsWith('..') || !existsSync(join(root, file))) throw new Error(`docs/${from}.md leads to ${to}, which isn't there`);
    const page = /^docs\/([\w-]+)\.md$/.exec(file)?.[1], lab = /^labs\/([\w-]+)$/.exec(file)?.[1];
    if (pages.includes(page)) return `${page}.html${end}`;
    if (labs.includes(lab)) return `../lab/${lab}/`;
    return `${repo}/${statSync(join(root, file)).isDirectory() ? 'tree' : 'blob'}/main/${file}${end}`;
  };
  const source = name => {
    const markdown = readFileSync(join(root, 'docs', `${name}.md`), 'utf8'), [wrong] = faults(markdown);
    if (wrong) throw new Error(`docs/${name}.md has a formula that GitHub would show wrongly: ${wrong}`);
    return markdown;
  };
  const text = name => html(source(name)).replace(/href="([^"]+)"/g, (_, to) => `href="${lead(name, to)}"`);

  const areas = [...Object.keys(JSON.parse(readFileSync(join(root, 'kit.json'), 'utf8')).areas), 'More guides'].map(area => [area, all.filter(it => it.area === area)]).filter(([, its]) => its.length);
  const menu = [['Start here', [['', 'All guides'], ['subjects.html', 'Subject map']]], ...areas.map(([area, its]) => [area, its.map(it => [`${it.name}.html`, it.title])])];
  const put = (name, title, body, more = {}) => writeFileSync(join(out, 'docs', `${name || 'index'}.html`), docPage({
    kit, title, here: name && `${name}.html`, menu, body, code: repo, links: [['./', 'Documentation'], ['subjects.html', 'Subjects'], [repo, 'Code']], head: '<link rel="icon" href="data:,">\n', ...more }));

  mkdirSync(join(out, 'docs'), { recursive: true });
  writeFileSync(join(out, 'docs/docs.css'), docsCss());
  writeFileSync(join(out, 'docs/docs.js'), docsScript());
  for (const name of pages) {
    put(name, name === 'subjects' ? 'Subject map' : all.find(it => it.name === name).title, text(name), {
      description: all.find(it => it.name === name)?.use, source: `<a href="${repo}/blob/main/docs/${name}.md">This page’s source</a>` });
  }
  put('', `${kit} documentation`, `<h1>${kit} documentation</h1>
<p>Each guide has the mathematics, how to call it, and what was checked and how. The <a href="subjects.html">subject map</a> says what is where.</p>
${areas.map(([area, its]) => `<h2>${safe(area)}</h2>
<ul>
${its.map(it => `<li><a href="${it.name}.html">${safe(it.title)}</a>${it.use && `. ${safe(it.use)}`}</li>`).join('\n')}
</ul>`).join('\n')}
<h2>Take part</h2>
<p>The <a href="${repo}/blob/main/docs/contributing.md">notes for contributors</a> say where things go and how to add a lab.</p>`,
  { description: `The guides of ${kit}: the mathematics, how to call it, and what was checked and how.`, contents: false });
  return pages;
}
