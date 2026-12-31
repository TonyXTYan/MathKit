import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {persistentSimplicialHomology as run} from '../../js/topology/index.js';
const sig=r=>r.intervals.map(z=>[z.dimension,z.birthIndex,z.birthLevel,z.deathIndex??-1,z.deathLevel??-1001].join(',')+':'+z.representative.join(',')+':'+(z.boundingWitness?.join(',')??'-')).join(';')||'-';
test('exact rank invariant fixtures and deterministic witnesses',()=>{
 for(const line of readFileSync(new URL('../fixtures/persistent-homology.txt',import.meta.url),'utf8').trim().split('\n')){
 const [inp,expected]=line.split('|'),f=inp==='-'?[]:inp.split(';').map(s=>{const [v,l]=s.split(':');return [v.split(',').map(Number),Number(l)]});
 assert.equal(sig(run(f)),expected);assert.deepEqual(run([...f].reverse()),run(f));
 }
});
test('guards',()=>{for(const bad of [null,Array(1),[[[],0]],[[[1,1],0]],[[[0],true]],[[[0],1001]],[[[32],0]]])assert.throws(()=>run(bad));assert.throws(()=>run(Array.from({length:32},(_,i)=>[[i,(i+1)%32,(i+4)%32],0])),/global simplex cap/);});
