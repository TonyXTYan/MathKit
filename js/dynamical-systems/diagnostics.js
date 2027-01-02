// Finite-data diagnostics of orbits and sampled flows. See docs/diagnostics.md.
function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected a finite number');
  return x;
}

function count(x, min = 1) {
  if (!Number.isSafeInteger(x) || x < min) throw new RangeError('Invalid count or index');
  return x;
}

function vector(x, n = x?.length) {
  if (!(Array.isArray(x) || x instanceof Float64Array) || !n || x.length !== n) {
    throw new RangeError('Expected a non-empty vector of the specified length');
  }
  return Array.from(x, finite);
}

function trajectory(points) {
  if (!Array.isArray(points) || points.length < 2) throw new RangeError('Need at least two samples');
  const n = points[0]?.length;
  return Array.from(points, x => vector(x, n));
}

const norm = v => finite(v.reduce((d, x) => Math.hypot(d, x), 0));

/** Iterate a map and its tangent action Dmap(x)·u. Renormalise after every step. */
export function lyapunov(map, tangent, x, u, steps, dt = 1, burn = 0) {
  count(steps);
  count(burn, 0);
  count(steps + burn);
  if (finite(dt) <= 0) throw new RangeError('Expected a positive sample interval');
  x = vector(x);
  u = vector(u, x.length);
  function normalise(z) {
    const length = norm(z);
    if (!length) throw new RangeError('Tangent direction collapsed');
    u = z.map(a => a/length);
    return Math.log(length);
  }
  normalise(u);
  let growth = 0;
  for (let i = 0; i < steps + burn; i++) {
    const g = normalise(vector(tangent(x.slice(), u.slice()), x.length));
    x = vector(map(x.slice()), x.length);
    if (i >= burn) growth += g;
  }
  return { state: x, direction: u, exponent: finite(growth / steps / dt) };
}

/** Each row restarts the scalar map at x0 and contains the next keep iterates after burn. */
export function bifurcationSweep(map, parameters, x0, burn, keep) {
  count(burn, 0);
  count(keep);
  count(burn + keep);
  finite(x0);
  return vector(parameters).map(p => {
    const row = [];
    let x = x0;
    for (let i = 0; i < burn + keep; i++) {
      x = finite(map(p, x));
      if (i >= burn) row.push(x);
    }
    return row;
  });
}

/** First matching lag over three complete cycles in the tail, or zero. */
export function detectPeriod(values, maxPeriod, tolerance) {
  const x = vector(values);
  count(maxPeriod);
  if (finite(tolerance) < 0) throw new RangeError('Expected a non-negative tolerance');
  for (let p = 1; p <= maxPeriod && 3*p <= x.length; p++) {
    let i = x.length - 2*p;
    while (i < x.length && Math.abs(x[i]-x[i-p]) <= tolerance) i++;
    if (i === x.length) return p;
  }
  return 0;
}

/** Linear section crossings, excluding each segment's start and including its end. */
export function poincareSection(points, axis, level, direction = 1) {
  const path = trajectory(points);
  finite(level);
  if (count(axis, 0) >= path[0].length || ![-1, 0, 1].includes(direction)) {
    throw new RangeError('Invalid section axis or direction');
  }
  const hits = [];
  for (let i = 1; i < path.length; i++) {
    const a = path[i-1], b = path[i];
    const up = a[axis] < level && level <= b[axis];
    const down = b[axis] <= level && level < a[axis];
    if ((up && direction >= 0) || (down && direction <= 0)) {
      const s = (level - a[axis]) / finite(b[axis] - a[axis]);
      hits.push(a.map((x, j) => j === axis ? level : finite((1-s)*x + s*b[j])));
    }
  }
  return hits;
}

/** Correlation sums at two radii, omitting time neighbours separated by at most skip samples. */
export function recurrenceStats(points, small, large, skip = 0) {
  const path = trajectory(points);
  if (finite(small) <= 0 || finite(large) <= small || count(skip, 0) >= path.length-1) {
    throw new RangeError('Expected 0 < small < large and at least one eligible pair');
  }
  let pairs = 0, inner = 0, outer = 0;
  for (let i = 0; i < path.length; i++) for (let j = i + skip + 1; j < path.length; j++) {
    const d = norm(path[i].map((x, k) => x-path[j][k]));
    pairs++;
    if (d <= small) inner++;
    if (d <= large) outer++;
  }
  const width = Math.log(large) - Math.log(small);
  if (!width) throw new RangeError('Indistinguishable log radii');
  return { pairs, inner, outer, dimension: inner ? Math.log(outer / inner) / width : null };
}
