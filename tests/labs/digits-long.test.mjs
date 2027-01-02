// A run that takes a while, in a file of its own so that it goes beside the others.
import assert from 'node:assert/strict';
import test from 'node:test';
import { open } from './page.mjs';

const LONG = '?scan=5&mode=learn&amount=1000&neurons=10&rate=1&seed=2'; // a run whose numbers grow out of hand after some 7900 steps

test('steps that are too long end the learning with a word about it, and it can go on with shorter ones', async () => {
  const page = await open(LONG);
  page.demo.querySelector('[data-pace="600"]').click();
  page.byId('train').click();
  page.pass(60, () => page.text('train') !== 'Pause');
  assert.match(page.text('learnt'), /^After [\d,]+ steps: .*out of hand/);
  assert.equal(page.text('train'), 'Go on learning');
  page.slide('rate', -1.5);
  page.byId('train').click();
  page.pass(0.5);
  assert.equal(page.text('train'), 'Pause');
  assert.doesNotMatch(page.text('learnt'), /out of hand/);
  page.byId('anew').click();
  assert.match(page.text('learnt'), /^After 0 steps/);
});
