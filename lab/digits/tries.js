import { DIGITS, HEART, placed } from './hand.js?v=a3930a338a';

/** What the two trained networks got right among the 1797 test scans, by how large their largest share was: in tenths from 0 to 1, [right, all]. It is a copy of the
 *  reliability table in data/digits/metadata.json, which the tests hold it to. */
export const SURE = {
  mlp: [[0, 0], [0, 0], [0, 0], [0, 1], [1, 5], [2, 7], [8, 11], [14, 22], [20, 32], [1672, 1719]],
  linear: [[0, 0], [0, 0], [0, 0], [0, 3], [7, 15], [17, 37], [23, 43], [26, 44], [92, 102], [1542, 1553]],
};

/** Something to try. Each sets everything that it doesn't name to what it was at the start. `scan` counts from 0, and `pick` is the neuron to show: its layer and its row.
 *  `reads` is what the network makes of it, which the tests check. */
export const TRIES = [
  { name: 'A clear 3', strokes: DIGITS[3][0], reads: 3 },
  { name: 'A 1 with a flag', strokes: DIGITS[1][1], reads: 7 },
  { name: 'A heart', strokes: HEART, reads: 7 },
  { name: 'Small, in a corner', strokes: placed(DIGITS[3][0], 0.5, 0.05, 0.05), fit: false, reads: 4 },
  { name: 'A scan it reads', scan: 0, reads: 0 },
  { name: 'A scan that fools it', scan: 1662, reads: 5 },
  { name: 'A scan in doubt', scan: 1605, reads: 1 },
  { name: 'No hidden layer', strokes: DIGITS[3][0], net: 'linear', pick: [0, 3], reads: 3 },
];
