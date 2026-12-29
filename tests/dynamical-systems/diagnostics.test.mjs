import { test } from 'node:test';
import assert from 'node:assert/strict';
import { lyapunov, detectPeriod, bifurcationSweep, poincareSection, recurrenceStats }
  from '@tonyxtyan/mathkit/dynamical-systems';

test('stretching over 1200 steps stays finite and scales with time', () => {
  const result = lyapunov(([x,y]) => [2*x, y/2], (_, [a,b]) => [2*a,b/2], [0,0], [1,1], 1200, 2, 30);
  assert.ok(Math.abs(result.exponent-Math.log(2)/2) < 1e-12);
  assert.deepEqual(result.direction, [1,0]);
  const decay = lyapunov(x => x, (_,u) => [u[0]/2], [0], [4], 10);
  assert.ok(Math.abs(decay.exponent+Math.log(2)) < 1e-12);
});

test('the tangent action uses the old point and burn steps update the direction', () => {
  const g = lyapunov(([x]) => [x*x], ([x],[u]) => [2*x*u], [2], [-3], 2, 1, 1);
  assert.deepEqual(g.state,[256]);
  assert.deepEqual(g.direction,[-1]);
  assert.ok(Math.abs(g.exponent-Math.log(8*32)/2) < 1e-12);
});

test('scalar sweeps restart for each parameter and period checks need three repeats', () => {
  const rows = bifurcationSweep((r,x) => r*x*(1-x),[2.9,3.2,3.5],0.2,1000,48);
  assert.deepEqual(rows.map(x => detectPeriod(x,16,1e-8)),[1,2,4]);
  assert.deepEqual(bifurcationSweep((p,x) => x+p,[1,2],0,1,2),[[2,3],[4,6]]);
  assert.equal(detectPeriod([1,2,1,2],2,0),0);
});

test('crossings are directed and a shared vertex belongs only to the first segment', () => {
  const path = [[-1,0],[0,1],[1,2],[-1,4]];
  assert.deepEqual(poincareSection(path,0,0),[[0,1]]);
  assert.deepEqual(poincareSection(path,0,0,-1),[[0,3]]);
  assert.deepEqual(poincareSection(path,0,0,0),[[0,1],[0,3]]);
});

test('two-radius count uses unordered pairs and excludes time neighbours', () => {
  const x = [[0],[1],[2],[3]];
  const r = recurrenceStats(x,1,2);
  assert.deepEqual([r.pairs,r.inner,r.outer],[6,3,5]);
  assert.ok(Math.abs(r.dimension-Math.log2(5/3))<1e-12);
  assert.deepEqual(recurrenceStats(x,1,2,1),{pairs:3,inner:0,outer:2,dimension:null});
});

test('invalid or collapsed samples are refused', () => {
  for (const f of [() => lyapunov(x => x, () => [0], [1], [1], 2),
    () => lyapunov(() => [0,0], (_,u) => u, [1], [1], 2),
    () => bifurcationSweep(() => Infinity,[1],1,0,1),
    () => detectPeriod([1,2,3],2,-1), () => recurrenceStats([[0],[1]],1,2,1),
    () => poincareSection([[1],[1,2]],0,0), () => poincareSection([[0],[1]],1,0)]) {
    assert.throws(f, RangeError);
  }
});
