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

import { ambiguity, copyDiscs, editableDiscs, editDisc, densityAt, defaults, discBounds } from '../../labs/tomography/scan.js';
import { projectionBound } from '../../labs/tomography/draw.js';

test('editable signed density survives exact replay, rejects malformed links, and sums overlap', () => {
  const original=copyDiscs();
  let next=editDisc(original,0,0,.38);
  next=editDisc(next,0,1,.38);
  next=editDisc(next,0,2,.24);
  next=editDisc(next,0,3,-.57);
  assert.deepEqual(editableDiscs(new URLSearchParams({discs:JSON.stringify(next)})),next);
  assert.notDeepEqual(original,next);
  for(const raw of ['[1,2]', '[[null]]', '{}', JSON.stringify([...original.slice(0,4),[.39,0,.15,1]])])
    assert.deepEqual(editableDiscs(new URLSearchParams({discs:raw})),original);
  assert.equal(densityAt([[0,0,.2,1],[0,0,.2,-.4]],0,0),.6);
  assert.throws(()=>editDisc(original,0,4,1),RangeError);
  assert.throws(()=>editDisc(original,0,1,NaN),RangeError);
  // All extreme centres and radii stay inside both the detector field and visible square.
  for(const x of discBounds[0]) for(const y of discBounds[1]) {
    const phantom=original.map((d,i)=>[x,y,.24,i%2?-1:1]);
    const data=scan({...defaults,angles:12, phantom});
    assert.ok(data.projections.every(row=>row.every(v=>Math.abs(v)<=projectionBound(phantom))));
    assert.ok(data.image(1).every(Number.isFinite));
    assert.ok(data.image(12).every(Number.isFinite));
    assert.ok(Math.abs(x)+.24<=.68&&Math.abs(y)+.24<=.68);
  }
});

test('missing-view challenge uses exact chord data at 45/135 and an extra independent 90', () => {
  const p=ambiguity();
  assert.deepEqual(p.angles,[45,135,90]);
  assert.ok(p.maxDifference[0]<2e-14);
  assert.ok(p.maxDifference[1]<2e-14);
  assert.ok(p.maxDifference[2]>.5);
  assert.equal(p.rows[0][0].length,detectors);
  assert.ok(p.rows[0][2].some(v=>v>.5));
  assert.ok(p.rows[1][2].every(v=>v<=.26+1e-14));
});
