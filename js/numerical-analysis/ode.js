// Fixed steps for the real vector system y′ = f(t, y). See docs/ode.md.

function finite(x) {
  if (!Number.isFinite(x)) throw new RangeError('Expected finite numbers throughout the step');
  return x;
}

function vector(values, size = values?.length) {
  if (!(Array.isArray(values) || values instanceof Float64Array) || !size || values.length !== size) {
    throw new RangeError('Expected a non-empty vector with the same length as the state');
  }
  // Snapshot each slope in case the callback reuses its output buffer.
  return Array.from(values, finite);
}

function step(f, t, state, h, fourthOrder) {
  if (typeof f !== 'function') throw new TypeError('Expected a derivative function');
  const y = vector(state);
  finite(t);
  if (finite(h) === 0) return y;
  const mid = t + h / 2, end = finite(t + h);
  if (mid === t || mid === end) throw new RangeError('Time step is too small to resolve its midpoint');

  const slope = (time, point) => vector(f(time, point), y.length);
  const shift = (dt, k) => y.map((x, i) => finite(x + dt * k[i]));
  const k1 = slope(t, y.slice());
  const k2 = slope(mid, shift(h / 2, k1));
  if (!fourthOrder) return shift(h, k2);

  const k3 = slope(mid, shift(h / 2, k2));
  const k4 = slope(end, shift(h, k3));
  const mean = k1.map((v, i) => v / 6 + k2[i] / 3 + k3[i] / 3 + k4[i] / 6);
  return shift(h, mean);
}

/** Advance y from t to t + h by the explicit midpoint method (order two). */
export function midpointStep(f, t, y, h) {
  return step(f, t, y, h, false);
}

/** Advance y from t to t + h by classical Runge–Kutta (order four). */
export function rk4Step(f, t, y, h) {
  return step(f, t, y, h, true);
}
