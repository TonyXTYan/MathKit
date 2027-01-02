// The first chapter of the tutorial, on the training set: what it says, and what it works out. The page around it is in tutorial.js.
import { DigitLearner } from '../../js/probability/index.js';

export const RATE = 0.3, SEED = 1, LONG = 500; // steps of practice in the fourth part
export const AMOUNTS = [10, 50, 200, 1000], SAME = 1000; // the scans to choose from, and the steps that each of them gets

/** Worked out when somebody first asks for it, and then kept: a chapter shouldn't make the page wait for what its later parts need. */
export const later = make => { let it; return () => it ??= make(); };
export const number = n => n.toLocaleString('en-GB');
/** A share in whole per cent that says 100 only of all, and 0 only of none. */
export const percent = (part, all) => `${part === all ? 100 : part === 0 ? 0 : Math.max(1, Math.min(99, Math.round(100 * part / all)))}%`;

/** A digit with its article: a 7, an 8. */
export const a = digit => `${digit === 8 ? 'an' : 'a'} ${digit}`;

export const counts = scans => scans.reduce((all, { digit }) => { all[digit]++; return all; }, new Array(10).fill(0));
/** All of them laid over each other: the mean ink of each cell. */
export const average = scans => Array.from({ length: 64 }, (_, k) => scans.reduce((all, { cells }) => all + cells[k], 0) / scans.length);

/** A network that has practised on `scans`. The same scans always give the same one. */
export function practised(scans, steps = SAME) {
  const it = new DigitLearner({ scans, seed: SEED });
  while (it.steps < steps) it.step(RATE);
  return it;
}
let kept = null;
/** The network of this tutorial: the one that practised LONG steps on `scans`. The chapters after the first take it apart. */
export function network(scans) { if (kept?.scans !== scans) kept = { scans, it: practised(scans, LONG) }; return kept.it; }
export const right = (learner, scans) => learner.answers(scans).filter((it, i) => it === scans[i].digit).length;

/** What becomes of a digit that was never shown: how its test scans are read, the digit most often taken for it, and how the others do. */
export function without(digit, practice, test) {
  const learner = practised(practice.filter(it => it.digit !== digit)), its = test.filter(it => it.digit === digit), others = test.filter(it => it.digit !== digit);
  const answers = learner.answers(its), read = new Array(10).fill(0);
  for (const it of answers) read[it]++;
  return { learner, answers, read, all: its.length, most: read.indexOf(Math.max(...read)), others: right(learner, others), rest: others.length };
}

/**
 * Where each scan of a wall stands. A group has `ids`, a `title`, and may have `row`, the digit whose row an id belongs to: then each digit that has any begins
 * a row of its own, with its name at the left. Everything is in pixels of a wall of this width.
 */
export function wall(groups, width) {
  const edge = groups.some(it => it.row) ? 26 : 2, wide = width > 590 ? 52 : 26, size = (width - edge - 2) / wide, place = new Map(), names = [], titles = [];
  let y = 2;
  for (const { title, ids, row } of groups) {
    if (title) { titles.push({ text: title, y: y + 15 }); y += 24; }
    for (const its of row ? Array.from({ length: 10 }, (_, d) => ids.filter(id => row(id) === d)) : [ids]) {
      if (!its.length) continue;
      if (row) names.push({ text: String(row(its[0])), y: y + size / 2 });
      its.forEach((id, i) => place.set(id, [edge + i % wide * size, y + Math.floor(i / wide) * size]));
      y += Math.ceil(its.length / wide) * size + (row ? 4 : 0);
    }
    y += 14;
  }
  return { place, names, titles, edge, size, wide, height: Math.ceil(y - 12) };
}

export const PARTS = [
  {
    name: 'Examples with answers',
    tells: 'Nobody tells the network what a 7 looks like. It gets examples instead: 1,000 scans of digits that people wrote, and for each one the digit that its writer meant. That is a training set. Press any scan to see its answer.',
  }, {
    name: 'What the network gets',
    tells: 'Each scan was shrunk to 8 by 8 cells, and a number from 0 to 16 says how much ink a cell has. Those 64 numbers and the answer are all that the network gets. What do you read here?',
  }, {
    name: 'A fair mix',
    tells: 'If nine in ten examples were a 1, a network could always say “1” and seem clever. So a training set needs enough of every digit, written in many ways. Sort the scans to see the mix.',
  }, {
    name: 'Practice',
    tells: 'A new network is full of random numbers, and gets about as many right as by guessing. To practise, it reads 32 scans, compares its answers with the right ones, and moves its 1,510 numbers a little towards a better result. Then it takes the next 32. The framed scans are those that it still misreads.',
  }, {
    name: 'Scans kept back',
    tells: 'Has the network learned to read, or does it only know its 1,000 scans by heart? To find out, 797 more scans were kept back. It never practises on them. They are called the test set.',
  }, {
    name: 'How many examples?',
    tells: 'Choose how many scans a new network may practise on. Each one gets the same 1,000 steps of practice, and then takes the same test.',
  }, {
    name: 'What it was never shown',
    tells: 'Take one digit out of the training set, and train a new network on the rest. What will it make of that digit in the test?',
  },
];
