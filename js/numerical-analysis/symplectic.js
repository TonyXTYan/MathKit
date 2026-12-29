// Separable systems q′ = drift(p), p′ = kick(q). See docs/symplectic.md.
// Read each row in time order. D changes only q, K changes only p.
function finite(value) {
  if (!Number.isFinite(value)) throw new RangeError('Expected finite numbers throughout the step');
  return value;
}

function vector(values, n = values?.length) {
  if ((!Array.isArray(values) && !(values instanceof Float64Array)) || !n || values.length !== n) {
    throw new RangeError('Expected non-empty vectors of equal length');
  }
  return Array.from(values, finite);
}

function method(stages) {
  return (drift, kick, q, p, h) => {
    if (typeof drift !== 'function' || typeof kick !== 'function') {
      throw new TypeError('Expected drift and kick functions');
    }
    q = vector(q);
    p = vector(p, q.length);
    if (finite(h) === 0) return { q, p };
    for (const [kind, weight] of stages) {
      const dt = finite(weight * h);
      if (dt === 0) throw new RangeError('Step too small to resolve a stage');
      const target = kind === 'D' ? q : p;
      const rate = vector(kind === 'D' ? drift(p.slice()) : kick(q.slice()), q.length);
      for (let i = 0; i < target.length; i++) target[i] = finite(target[i] + dt * rate[i]);
    }
    return { q, p };
  };
}

export const symplecticEulerKickStep = method([['K', 1], ['D', 1]]);
export const symplecticEulerDriftStep = method([['D', 1], ['K', 1]]);
export const positionVerletStep = method([['D', 0.5], ['K', 1], ['D', 0.5]]);
export const ruth3Step = method([
  ['K', 7 / 24], ['D', 2 / 3], ['K', 3 / 4], ['D', -2 / 3], ['K', -1 / 24], ['D', 1],
]);

// Compose velocity Verlet substeps, combining neighbouring half kicks.
function verlet(weights) {
  const stages = [];
  let previous = 0;
  for (const w of weights) {
    stages.push(['K', (previous + w) / 2], ['D', w]);
    previous = w;
  }
  stages.push(['K', previous / 2]);
  return method(stages);
}

function triple(weights, power) {
  const a = 1 / (2 - 2 ** (1 / power));
  return [a, 1 - 2 * a, a].flatMap(scale => weights.map(w => w * scale));
}

const fourth = triple([1], 3);
export const velocityVerletStep = verlet([1]);
export const yoshida4Step = verlet(fourth);
export const yoshida6Step = verlet(triple(fourth, 5));
