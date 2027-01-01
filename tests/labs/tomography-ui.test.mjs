import assert from 'node:assert/strict';
import test from 'node:test';
import { imageStats, projectionLimit } from '../../labs/tomography/draw.js';
import { scan, size, detectors } from '../../labs/tomography/scan.js';
test('fixed projection bound covers every sample, without per-scan normalization', () => {
  for (const angles of [12, 48, 96]) for (const span of [15, 90, 180]) {
    const data = scan({angles, span, filter:'ramp'});
    assert.ok(data.projections.every(row=>row.length===detectors && row.every(v=>Math.abs(v)<=projectionLimit)));
  }
});
test('signed overflow statistics disclose raw overshoot rather than clamping', () => {
  assert.deepEqual(imageStats([-2,-1,0,1,3]),{min:-2,max:3,below:1,above:1});
  const data = scan({angles:48,span:180,filter:'ramp'});
  const result = data.image(48);
  assert.equal(result.length,size*size);
  assert.ok(imageStats(result).above > 0);
  assert.ok(imageStats(result).max > 1);
});
