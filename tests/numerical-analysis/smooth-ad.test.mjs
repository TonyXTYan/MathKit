import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {smoothGraph} from '@tonyxtyan/mathkit/numerical-analysis';
const fields=['values','tangent','second','outputValues','jvp','directionalSecond','vjp','hvp','weightedValue','weightedDirectionalSecond'];
const vector=s=>s.split(',').map(Number);
const flatten=r=>fields.flatMap(k=>r[k]);
test('independent exact-stored symbolic smooth DAG',()=>{
 for(const row of readFileSync(new URL('../fixtures-smooth-ad.txt',import.meta.url),'utf8').trim().split('\n')){
  const [n,x,o,d,w,expected]=row.split('|'),r=smoothGraph(n.split(';').map(vector),vector(x),vector(o),vector(d),vector(w)),got=flatten(r),want=vector(expected);
  assert.equal(got.length,want.length);got.forEach((a,i)=>assert.ok(Math.abs(a-want[i])<=2e-10*Math.max(1,Math.abs(want[i])),`${i}: ${a} vs ${want[i]}`));
 }
});
test('boundaries, duplicated outputs, cancellation and domain refusal',()=>{
 let r=smoothGraph([[1,0,0],[9,0,0]],[-230],[1],[1],[1]);
 for(const a of [r.outputValues[0],r.jvp[0],r.vjp[0],r.hvp[0],r.directionalSecond[0]])assert.ok(Math.abs(a/Math.exp(-230)-1)<1e-13);
 r=smoothGraph([[1,0,0]],[1],[0,0,0],[1],[1e100,1,-1e100]);assert.equal(r.vjp[0],1);assert.equal(r.weightedValue,1);
 r=smoothGraph([[1,0,0],[12,0,0],[12,0,2]],[0],[1,2],[2],[1,1]);assert.deepEqual(r.directionalSecond,[0,8]);
 const run=(n,x=1)=>smoothGraph(n,[x],[n.length-1],[1],[1]);
 for(const f of [()=>run([[1,0,0],[6,0,0]],0),()=>run([[1,0,0],[10,0,0]],0),()=>run([[1,0,0],[11,0,0]],0),()=>run([[1,0,0],[12,0,-1]],0),()=>run([[1,0,0],[7,0,0]],2**20+1),()=>run([[1,0,0],[9,0,0]],231),()=>run([[0,1e-200,0],[0,1e-100,0],[4,0,1]]),()=>run([[0,1e100,0],[0,2,0],[4,0,1]]),()=>run([[2,0,0]]),()=>run([[13,0,0]]),()=>run([[1,0,0],[12,0,9]]),()=>run([[0,NaN,0]]),()=>smoothGraph([[1,0,0]],[1],[1],[1],[1]),()=>smoothGraph([[1,0,0]],[1],[0],[1],[1,2]),()=>run([[1,0,0],[2,0,0]],true)])assert.throws(f);
});
