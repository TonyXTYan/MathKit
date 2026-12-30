import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync,readdirSync} from 'node:fs';
import {radonForward,radonAdjoint,radonSlice,radonReconstruct,radonDisk} from '../../js/analysis/index.js';
const arr=s=>s.split(',').map(Number),rows=(a,n)=>Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));
test('independent exact finite projection and inverse fixtures',()=>{
 let cases=0;
 for(const f of readdirSync(new URL('../fixtures/',import.meta.url)).filter(x=>x.startsWith('finite-radon-'))){
  for(const line of readFileSync(new URL('../fixtures/'+f,import.meta.url),'utf8').trim().split('\n')){
   cases++;const q=line.split('|'),p=+q[1];
   if(q[0]==='fa'){const d=arr(q[2]);assert.deepEqual(radonForward(p,arr(q[3]),d),rows(arr(q[5]),p));assert.deepEqual(radonAdjoint(p,rows(arr(q[4]),p),d),arr(q[6]));}
   else if(q[0]==='slice')assert.deepEqual(radonSlice(p,arr(q[2]),+q[3],+q[4]),{frequency:arr(q[5]),projectionBuckets:arr(q[6]),imageBuckets:arr(q[6])});
   else if(q[0]==='rec')assert.deepEqual(radonReconstruct(p,rows(arr(q[3]),p),+q[2]),{numerators:arr(q[4]),denominator:+q[5],backprojection:arr(q[6]),normalResidual:arr(q[7])});
   else{const g=radonDisk(p,+q[2],+q[3]);assert.deepEqual(g.chordSquared,arr(q[4]));assert.ok(Math.abs(g.chord-+q[5])<=2e-14*Math.max(+q[5],1e-300));}
  }
 }
 assert.equal(cases,156);
});
test('invalid grids, limited directions, sharp noise and disk tangency',()=>{
 for(const x of [[4,[0],[0]],[2,[0,0,0,0],[0,0]],[2,[0,0,0,0],[]],[2,[0,0,0,0],[3]],[2,[0,0,0,10001],[0]],[2,[0,0,0,true],[0]],[2,Array(4),[0]]])assert.throws(()=>radonForward(...x));
 assert.throws(()=>radonAdjoint(2,[[0,1000001]],[0]));assert.throws(()=>radonReconstruct(2,[[0,0]],0));assert.throws(()=>radonReconstruct(2,[[0,0],[0,0],[0,0]],-1));assert.throws(()=>radonSlice(2,[0,0,0,0],0,2));
 for(const x of [[0,0,1],[1,10001,1],[1,0,0]])assert.throws(()=>radonDisk(...x));
 assert.deepEqual(radonDisk(9,-9,1),{chordSquared:[0,1],chord:0});
 for(const p of [2,3,5,7]){
  const x=Array(p*p).fill(0),y=x.slice();x[0]=1;y[1]=1;
  assert.deepEqual(radonForward(p,x,[0]),radonForward(p,y,[0]));
  const rays=Array.from({length:p+1},()=>Array.from({length:p},(_,i)=>i===0?1:-1));const g=radonReconstruct(p,rays);
  assert.equal(g.numerators[0]*p,(2*p-1)*g.denominator);
 }
});
