// The digit lab's page, pressed like a visitor would, in the stand-in for a browser of page.mjs.
import assert from 'node:assert/strict';
import test from 'node:test';
import { DigitLearner } from '../../js/probability/index.js';
import { open } from './page.mjs';

const line = [[0.5, 0.1], [0.5, 0.3], [0.5, 0.5], [0.5, 0.7], [0.5, 0.9]];

test('the first stroke of a visitor doesn’t join the digit that wrote itself', async () => {
  const shown = await open();
  shown.pass(3);
  shown.stroke(...line);
  const over = shown.text('why');
  shown.byId('clear').click();
  shown.stroke(...line);
  assert.equal(shown.text('why'), over);
  assert.match(shown.text('state'), /1$/);
});

test('a control does what it says the first time, also while the digit writes itself', async () => {
  const page = await open();
  page.pass(3); // the digit is on its way through the network
  assert.equal(page.text('go'), 'Pause');
  const at = page.byId('time').valueAsNumber;
  page.byId('go').click();
  assert.equal(page.text('go'), 'Play');
  assert.ok(Math.abs(page.byId('time').valueAsNumber - at) <= 1 && at > 0 && at < 1000);
  page.pass(0.1);
  assert.ok(!page.moving());
  const slid = await open();
  slid.pass(3);
  slid.slide('time', 300);
  assert.equal(slid.byId('time').valueAsNumber, 300);
  const pulled = await open();
  pulled.pass(3);
  pulled.slide('weight', 5);
  assert.equal(pulled.byId('weight').valueAsNumber, 5);
  assert.match(pulled.text('changes'), /changed one number/);
});

test('less motion stops the digit that writes itself, at once', async () => {
  const page = await open();
  page.pass(1);
  page.calm();
  page.pass(0.1);
  assert.ok(!page.moving());
  assert.match(page.text('state'), /3$/);
  const still = await open('', { less: true });
  assert.ok(!still.moving());
});

test('a press before the numbers are here does no harm', async () => {
  const page = await open('', { wait: true });
  page.tab('learn').click();
  page.byId('train').click();
  page.byId('clear').click();
  page.stroke(...line);
  page.arrive();
  assert.ok((await page.ready).link);
  assert.equal(page.demo.dataset.mode, 'read');
  page.tab('learn').click();
  assert.equal(page.demo.dataset.mode, 'learn');
});

test('preparing the drawing leaves numbers alone that came from no drawing', async () => {
  const page = await open(`?ink=${'0'.repeat(20)}gg${'0'.repeat(42)}`), link = (await page.ready).link;
  const before = new URLSearchParams(link()).get('ink');
  page.byId('fit').checked = false;
  page.byId('fit').fire('change');
  assert.equal(new URLSearchParams(link()).get('ink'), before);
});

test('what was changed under Read is still there after a visit to Learn', async () => {
  const page = await open('?scan=3');
  page.byId('silence').click();
  page.slide('weight', 4);
  const was = page.text('changes');
  assert.match(was, /switched off one neuron and changed one number/);
  page.tab('learn').click();
  page.tab('tutorial').click();
  page.tab('learn').click();
  page.tab('read').click();
  assert.equal(page.text('changes'), was);
  page.byId('undo').click();
  assert.match(page.text('changes'), /switched off one neuron\./);
  page.byId('redo').click();
  page.tab('learn').click();
  page.byId('clear').click();
  page.stroke(...line);
  page.tab('read').click();
  assert.equal(page.text('what'), 'Your drawing');
  page.byId('undo').click(); // the digit from before comes back, and the network stays changed
  assert.equal(page.text('what'), 'A scan');
  assert.equal(page.text('changes'), was);
});

test('steps that are too long end the learning with a word about it, and it can go on with shorter ones', async t => {
  const { step } = DigitLearner.prototype; // when a run gets out of hand hangs on the last place of every number, so here it is after 40 steps, in every browser
  t.after(() => { DigitLearner.prototype.step = step; });
  DigitLearner.prototype.step = function (rate, ...more) { if (rate > 0.9 && this.steps === 40) throw new RangeError('step'); return step.call(this, rate, ...more); };
  const page = await open('?scan=5&mode=learn&amount=1000&neurons=10&rate=1&seed=2');
  page.byId('train').click();
  page.pass(5, () => page.text('train') !== 'Pause');
  assert.match(page.text('learnt'), /^After 40 steps: .*out of hand/);
  assert.equal(page.text('train'), 'Go on learning');
  page.byId('train').click();
  page.pass(0.1);
  assert.match(page.text('learnt'), /^After 40 steps: .*out of hand/);
  page.slide('rate', -1.5);
  page.byId('train').click();
  page.pass(0.5);
  assert.equal(page.text('train'), 'Pause');
  assert.doesNotMatch(page.text('learnt'), /out of hand/);
  page.byId('anew').click();
  assert.match(page.text('learnt'), /^After 0 steps/);
});

test('a finger works the numbers in a browser that doesn’t say so of a click', async () => {
  const page = await open('?scan=3'), seen = page.byId('seen'), at = { clientX: 20, clientY: 20, pointerId: 1 };
  seen.fire('pointerdown', { ...at, pointerType: 'touch' });
  assert.equal(page.text('what'), 'A scan'); // it may be scrolling past
  seen.fire('click', at);
  assert.equal(page.text('what'), 'Your drawing');
});

test('a screen reader hears where things end, and the keyboard stays where the page goes on', async () => {
  const page = await open(), live = id => page.byId(id).getAttribute('aria-live');
  page.pass(1);
  assert.equal(live('state'), 'off');
  page.byId('begin').click();
  assert.equal(page.document.activeElement.id, 'topic');
  const last = await open('?mode=tutorial&chapter=4&step=4');
  last.button('Start the race', last.byId('act')).click();
  last.pass(1);
  assert.equal(last.byId('came').getAttribute('aria-live'), 'off');
  last.pass(20, () => !last.moving());
  assert.equal(last.byId('came').getAttribute('aria-live'), 'polite');
  assert.match(last.text('came'), /^After 60 steps/);
  last.byId('stepon').click();
  last.byId('stepon').click();
  assert.equal(last.demo.dataset.mode, 'learn');
  assert.equal(last.document.activeElement, last.tab('learn'));
});

test('a race that somebody walks away from begins anew', async () => {
  const page = await open('?mode=tutorial&chapter=4&step=4'), act = page.byId('act');
  page.button('Start the race', act).click();
  page.pass(1);
  page.byId('stepback').click();
  page.pass(0.1);
  assert.ok(!page.moving());
  page.byId('stepon').click();
  assert.ok(page.button('Start the race', act));
});
