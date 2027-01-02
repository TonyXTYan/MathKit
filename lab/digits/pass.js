// How one digit goes through a network, in time. Every number that the page shows on the way is a real one: a sum after its first n parts, or the shares of the scores
// turned up from nought to full. At the end stand the very numbers of digitForward. This knows nothing of the page.
import { stableSoftmax } from '../../js/probability/index.js?v=dd2647f07f';

export const INPUTS = 64;

/** The parts of the way: a name and how many seconds it takes at the usual speed. With one layer the cells go straight into the scores. */
export const phases = layers => layers === 2 ? [['weigh', 5], ['pass', 1.2], ['add', 4], ['share', 1.6]] : [['weigh', 5], ['share', 1.6]];
export const length = layers => phases(layers).reduce((all, [, seconds]) => all + seconds, 0);
/** When each part is over. */
export const stops = layers => { let all = 0; return phases(layers).map(([, seconds]) => all += seconds); };

const upTo = (row, bias, input, n) => { let sum = bias; for (let k = 0; k < n; k++) sum += row[k] * input[k]; return sum; };

/** The state at `t` seconds of the way of `forward`, which is digitForward(model, …). `n` is how many parts of the sums are in, `hidden` has each hidden neuron's sum and
 *  what it passes on, `scores` and `shares` belong to the ten answers. What hasn't begun yet is null. */
export function passAt(model, forward, t) {
  const two = model.length === 2, all = phases(model.length);
  let index = 0, left = Math.max(0, t);
  while (index < all.length - 1 && left >= all[index][1]) left -= all[index++][1];
  const over = t >= length(model.length) - 1e-9; // the rounding of the sum of the seconds must not keep it from its end
  if (over) index = all.length - 1;
  const [name, seconds] = all[index], part = over ? 1 : Math.min(1, left / seconds), done = index === all.length - 1 && part === 1;
  const last = model.at(-1), into = forward.layers.at(-1);
  const sums = ({ weights, bias }, layer, n) => n >= layer.input.length ? layer.preActivation.slice() : weights.map((row, i) => upTo(row, bias[i], layer.input, n));
  const at = { phase: name, part, done, n: 0, hidden: null, scores: null, shares: null };
  if (name === 'weigh') {
    at.n = Math.min(INPUTS, Math.floor(part * (INPUTS + 1)));
    const now = sums(model[0], forward.layers[0], at.n);
    if (two) at.hidden = now.map(sum => ({ sum, out: null })); else at.scores = now;
    return at;
  }
  if (two) {
    const { preActivation, usedActivation } = forward.layers[0];
    at.hidden = preActivation.map((sum, j) => ({ sum, out: usedActivation[j] }));
    if (name === 'pass') return at;
  }
  if (name === 'add') {
    at.n = Math.min(into.input.length, Math.floor(part * (into.input.length + 1)));
    at.scores = sums(last, into, at.n);
    return at;
  }
  at.n = into.input.length;
  at.scores = forward.logits.slice();
  at.shares = part === 1 ? forward.probabilities.slice() : stableSoftmax(forward.logits.map(a => a * part)).probabilities;
  return at;
}

/** The sum of one neuron after each of its parts: first the bias alone, at last what digitForward has. */
export function running({ weights, bias, input, preActivation }) {
  const all = [bias];
  for (let k = 0; k < weights.length; k++) all.push(all[k] + weights[k] * input[k]);
  all[all.length - 1] = preActivation;
  return all;
}
