// Rotations of three-dimensional space as 3 × 3 matrices, given as arrays of rows.

const IDENTITY = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

function check(w) {
  if (w.length !== 3 || !w.every(Number.isFinite)) throw new RangeError('Expected three finite components');
}

/** The skew-symmetric matrix K with K v = w × v. */
export function crossProductMatrix(w) {
  check(w);
  const [x, y, z] = w;
  return [[0, -z, y], [z, 0, -x], [-y, x, 0]];
}

/**
 * The rotation exp(K) for the rotation vector w: by |w| radians about w, right-handed, acting on column vectors.
 *
 * Rodrigues' formula in the form cos θ 1 + (sin θ/θ) K + ((1 − cos θ)/θ²) w wᵀ with θ = |w|. The last factor is
 * written with sin(θ/2), so that a small angle loses no digits.
 */
export function rotationMatrix(w) {
  const K = crossProductMatrix(w);
  const angle = Math.hypot(...w);
  if (angle === 0) return IDENTITY.map((row) => [...row]);
  const a = Math.sin(angle) / angle;
  const b = (Math.sin(angle / 2) / (angle / 2)) ** 2 / 2;
  return IDENTITY.map((row, i) =>
    row.map((one, j) => Math.cos(angle) * one + a * K[i][j] + b * w[i] * w[j]));
}
