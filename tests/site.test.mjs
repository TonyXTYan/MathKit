import assert from 'node:assert/strict';
import { mkdtempSync, readFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import test from 'node:test';
import { astray, changed } from '../tools/pages/take.mjs';
import { wrong } from '../tools/pages/site.mjs';
import { KIT, root, write } from '../tools/site.mjs';

test('the shared pages are as they were taken, and the README opens with the words of the front page', () => {
  assert.deepEqual(changed(), []);
  assert.equal(astray(), undefined);
});

test('every lab has its files and an entry in the shared list, and every entry has a lab', () => {
  assert.deepEqual(wrong(KIT, root), []);
});

test('the site is built, with a page for each lab', () => {
  const out = mkdtempSync(join(tmpdir(), 'site-'));
  try {
    const names = write(out, { films: false });
    const front = readFileSync(join(out, 'index.html'), 'utf8');
    assert.match(front, new RegExp(`<h1>${KIT}</h1>`));
    for (const name of names) {
      assert.ok(front.includes(`href="lab/${name}/"`), name);
      assert.doesNotMatch(readFileSync(join(out, 'lab', name, 'index.html'), 'utf8'), /undefined|\[object/, name);
    }
    if (!names.length) assert.match(front, /The first labs are on the way/);
  } finally {
    rmSync(out, { recursive: true });
  }
});
