// Rotations of three-dimensional space as 3 × 3 matrices, given as arrays of rows.

const IDENTITY = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

function check(w) {
  // Array.from fills the holes of a sparse array, which `every` would skip.
  if (w.length !== 3 || !Array.from(w).every(Number.isFinite)) throw new RangeError('Expected three finite components');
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
 * Rodrigues' formula in the form cos θ 1 + sin θ N + 2 sin²(θ/2) n nᵀ, with θ = |w|, n = w/θ and N the matrix of
 * n × v. The half angle keeps the digits of a small rotation, and the unit vector n avoids powers of θ that leave the
 * range of a double. |w| itself has to be finite.
 */
export function rotationMatrix(w) {
  check(w);
  const angle = Math.hypot(...w);
  if (!Number.isFinite(angle)) throw new RangeError('The rotation angle must be finite');
  if (angle === 0) return IDENTITY.map((row) => [...row]);
  const n = w.map((x) => x / angle);
  const N = crossProductMatrix(n);
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  const b = 2 * Math.sin(angle / 2) ** 2;
  return IDENTITY.map((row, i) => row.map((one, j) => c * one + s * N[i][j] + b * n[i] * n[j]));
}
