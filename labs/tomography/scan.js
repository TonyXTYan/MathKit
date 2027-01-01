// The lab and its moving card share this experiment. All lengths use the detector half-range as the unit.
import { diskParallelSinogram, parallelFilteredBackprojection } from '../../js/analysis/euclidean-fbp.js';

export const discs = [[-.38, .25, .21, 1], [.32, .34, .16, .72], [.2, -.33, .24, 1], [-.34, -.28, .12, -.72], [.02, .03, .105, -.55]];
export const extent = .68, detectors = 128, size = 96;
export const defaults = { angles: 48, span: 180, angle: 12, detector: detectors / 2, filter: 'ramp' };

/** Ignore malformed links. The chosen angle is an index in the original set of projections. */
export function settings(query) {
  const read = (key, lo, hi, fallback, by = 1) => {
    const value = query.get(key);
    return /^\d+$/.test(value) && +value >= lo && +value <= hi && (+value - lo) % by === 0 ? +value : fallback;
  };
  const angles = read('angles', 12, 96, defaults.angles, 4);
  return {
    angles, span: read('span', 15, 180, defaults.span, 5),
    angle: read('angle', 0, angles - 1, Math.min(angles - 1, defaults.angle)),
    detector: read('detector', 0, detectors - 1, defaults.detector),
    filter: query.get('filter') === 'hann' ? 'hann' : defaults.filter,
    shown: read('shown', 1, angles, angles),
  };
}

/** The central point on a ray lies at t along the normal. Its direction is perpendicular to that normal. */
export function ray(theta, t) {
  const c = Math.cos(theta), s = Math.sin(theta);
  return { x: t * c, y: t * s, dx: -s, dy: c };
}

// Project the corners of the square onto the detector to find the visible interval.
export function inView(theta, t) {
  return Math.abs(t) <= extent * (Math.abs(Math.cos(theta)) + Math.abs(Math.sin(theta)));
}

export function scan({ angles, span, filter }) {
  const sino = diskParallelSinogram(discs, detectors, angles, 1, span * Math.PI / 180);
  const full = parallelFilteredBackprojection(sino.projections, 1, size, extent, sino.angleSpan, filter);
  const { grid, filteredProjections, angleStep, detectorSpacing } = full;
  const pixels = new Float64Array(size * size);
  let used = 0;

  // Add the next filtered projection without resampling those already shown. The library checks
  // that every pixel centre projects strictly inside the measured detector interval at this extent.
  function add(k) {
    const row = filteredProjections[k], theta = sino.angles[k];
    const cx = Math.cos(theta) / detectorSpacing, cy = Math.sin(theta) / detectorSpacing;
    let at = 0;
    for (const y of grid) {
      const start = y * cy + (detectors - 1) / 2;
      for (const x of grid) {
        const t = start + x * cx, j = Math.floor(t), f = t - j;
        pixels[at++] += angleStep * ((1 - f) * row[j] + f * row[j + 1]);
      }
    }
  }

  // Use the compensated sum of the reference implementation for the finished picture.
  const complete = full.image.flat();
  function image(count) {
    if (!Number.isInteger(count) || count < 1 || count > angles) throw new RangeError('number of views');
    if (count === angles) return complete;
    if (count < used) { used = 0; pixels.fill(0); }
    while (used < count) add(used++);
    return pixels;
  }
  return { ...sino, image };
}
