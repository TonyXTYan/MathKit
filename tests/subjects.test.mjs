import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import test from 'node:test';

const root = new URL('../', import.meta.url);

test('the subject map and the package list every folder of js/', () => {
  const map = readFileSync(new URL('docs/subjects.md', root), 'utf8');
  const { exports } = JSON.parse(readFileSync(new URL('package.json', root), 'utf8'));
  const folders = readdirSync(new URL('js/', root), { withFileTypes: true }).filter((e) => e.isDirectory());
  assert.ok(folders.length);
  for (const { name } of folders) {
    assert.ok(map.includes(`(../js/${name}/)`), `${name} is missing from docs/subjects.md`);
    assert.equal(exports[`./${name}`], `./js/${name}/index.js`);
  }
});

test('the areas of the labs are the subjects of the map', () => {
  const map = readFileSync(new URL('docs/subjects.md', root), 'utf8');
  const table = map.split('## Find by subject')[1].split('## Find by use')[0];
  const subjects = [...table.matchAll(/^\| (?!Subject|---)([^|]+?) \|/gm)].map((it) => it[1].split(':')[0]);
  const { areas } = JSON.parse(readFileSync(new URL('tools/pages/labs.json', root), 'utf8'));
  assert.deepEqual(Object.keys(areas.MathKit), subjects);
});
