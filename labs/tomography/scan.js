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

// The editable domain always fits the bounded library field and the displayed square.
export const discBounds = [[-.38,.38],[-.38,.38],[.05,.24],[-1,1]];
export const copyDiscs = () => discs.map(d => [...d]);
export function editableDiscs(query) {
  const raw = query.get('discs');
  if (raw === null || raw.length > 512) return copyDiscs();
  try {
    const value = JSON.parse(raw);
    if (!Array.isArray(value) || value.length !== discs.length ||
        value.some(d => !Array.isArray(d) || d.length !== 4 ||
          d.some((v,k) => typeof v !== 'number' || !Number.isFinite(v) ||
             v < discBounds[k][0] || v > discBounds[k][1]))) return copyDiscs();
    return value.map(d => [...d]);
  } catch { return copyDiscs(); }
}

export function editDisc(phantom, index, field, value) {
  if (!Number.isInteger(index) || index < 0 || index >= phantom.length ||
      !Number.isInteger(field) || field < 0 || field > 3 || !Number.isFinite(value))
    throw new RangeError('disc edit');
  const next = phantom.map(d => [...d]), [lo,hi] = discBounds[field];
  next[index][field] = Math.min(hi, Math.max(lo, value));
  return next;
}
export function densityAt(phantom, x, y) {
  return phantom.reduce((sum,[cx,cy,r,a]) => sum + ((x-cx)**2 + (y-cy)**2 <= r*r ? a : 0),0);
}

// Two disks horizontal and vertical have the same 45° and 135° projected centres.
// The third direction (90°) separates the cases. Both sets are evaluated using the
// reviewed exact chord model, not a hand-drawn graph or a fabricated result.
export const puzzleDiscs = [
  [[-.30,0,.13,1],[.30,0,.13,1]],
  [[0,-.30,.13,1],[0,.30,.13,1]]
];
export function ambiguity() {
  const two = puzzleDiscs.map(ds => diskParallelSinogram(ds, detectors, 2, 1));
  const three = puzzleDiscs.map(ds => diskParallelSinogram(ds, detectors, 3, 1));
  const pair = (a,b) => a.map((v,i) => v-b[i]);
  const differences = [pair(two[0].projections[0],two[1].projections[0]),
    pair(two[0].projections[1],two[1].projections[1]),
    pair(three[0].projections[1],three[1].projections[1])];
  const rows = [0,1].map(k => [two[k].projections[0],two[k].projections[1],three[k].projections[1]]);
  return { rows, angles:[45,135,90], detectorCentres:two[0].detectors,
    maxDifference:differences.map(row=>Math.max(...row.map(Math.abs))) };
}

export function scan({ angles, span, filter, phantom = discs }) {
  const sino = diskParallelSinogram(phantom, detectors, angles, 1, span * Math.PI / 180);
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
  return { ...sino, image, discs: phantom.map(d=>[...d]) };
}
