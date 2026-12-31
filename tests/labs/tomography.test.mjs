import assert from 'node:assert/strict';
import test from 'node:test';
import { defaults, detectors, discs, extent, inView, ray, scan, settings, size } from '../../labs/tomography/scan.js';
import { parallelFilteredBackprojection } from '../../js/analysis/euclidean-fbp.js';

const read = s => settings(new URLSearchParams(s));

test('a ray beyond a side may still cross a corner of the object view', () => {
  assert.equal(inView(0, extent), true);
  assert.equal(inView(0, .8), false);
  assert.equal(inView(Math.PI / 4, .8), true);
  assert.equal(inView(3 * Math.PI / 4, -.8), true);
  assert.equal(inView(Math.PI / 4, -.99), false);
});

test('a link restores a partial scan, including the selected ray and window', () => {
  const state = { angles: 36, span: 45, angle: 35, detector: 102, filter: 'hann', shown: 5 };
  assert.deepEqual(read(new URLSearchParams(state)), state);
  assert.deepEqual(read('angles=13&angle=-1&span=200&detector=NaN&filter=bad&shown=0'), { ...defaults, shown: defaults.angles });
  assert.deepEqual(read('angles=12&angle=100&shown=24&span=18'), { ...defaults, angles: 12, angle: 11, shown: 12 });
});

test('the selected line is at the detector offset and its intersections give the selected sinogram entry', () => {
  const data = scan(defaults);
  for (const i of [0, 12, 17, 47]) for (let j = 0; j < detectors; j++) {
    const theta = data.angles[i], t = data.detectors[j], r = ray(theta, t);
    for (const u of [-1, 0, 1]) {
      const offset = (r.x + u * r.dx) * Math.cos(theta) + (r.y + u * r.dy) * Math.sin(theta);
      assert.ok(Math.abs(offset - t) < 1e-14);
    }
    let length = 0;
    for (const [x, y, radius, a] of discs) {
      // Intersect the line p + u d with each circle by solving a quadratic in u.
      const b = (r.x - x) * r.dx + (r.y - y) * r.dy;
      const c = (r.x - x) ** 2 + (r.y - y) ** 2 - radius ** 2;
      length += 2 * a * Math.sqrt(Math.max(0, b * b - c));
    }
    assert.ok(Math.abs(length - data.projections[i][j]) < 2e-12);
  }
});

test('partial scans keep the original angle step, also when going backwards or changing the filter', () => {
  for (const filter of ['ramp', 'hann']) {
    const state = { ...defaults, angles: 12, span: filter === 'ramp' ? 180 : 15, filter };
    const data = scan(state);
    for (const count of [1, 9, 4, 12]) {
      const masked = data.projections.map((row, i) => i < count ? row : row.map(() => 0));
      const reference = parallelFilteredBackprojection(masked, 1, size, extent, data.angleSpan, filter).image.flat();
      const image = data.image(count);
      assert.equal(image.length, size * size);
      let err = 0;
      for (let i = 0; i < image.length; i++) err = Math.max(err, Math.abs(image[i] - reference[i]));
      assert.ok(err < 2e-12, 'maximum difference ' + err);
    }
    for (const count of [0, 1.5, 13]) assert.throws(() => data.image(count), RangeError);
  }
});

test('the complete image has the right signs and orientation at the five centres', () => {
  const data = scan(defaults), image = data.image(defaults.angles);
  const index = v => Math.floor((v / extent + 1) * size / 2);
  for (const [x, y, r, amplitude] of discs) {
    assert.ok(Math.abs(x) + r <= extent && Math.abs(y) + r <= extent);
    assert.equal(Math.sign(image[index(y) * size + index(x)]), Math.sign(amplitude));
  }
});
