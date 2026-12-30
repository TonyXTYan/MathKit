import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {continuedFraction,reduceLattice} from '../../js/algebra-number-theory/index.js';
const arr=s=>s.split(',').map(Number),pairs=a=>[a.slice(0,2),a.slice(2)];
test('exact SymPy fixture parity',()=>{
 for(const line of readFileSync(new URL('../fixtures/number-theory-lattices.txt',import.meta.url),'utf8').trim().split('\n')){
  const p=line.split('|');
  if(p[0]==='cf')assert.deepEqual(continuedFraction(+p[1],+p[2]),p[3].split(';').map(arr));
  else assert.deepEqual(reduceLattice(arr(p[1]),arr(p[2])),{basis:pairs(arr(p[3])),transform:pairs(arr(p[4])),determinant:+p[5],reciprocalNumerators:pairs(arr(p[6])),reciprocalDenominator:+p[7],steps:+p[8]});
 }
});
test('signed floor, input guards and tied reduced vectors',()=>{
 assert.deepEqual(continuedFraction(-1,2),[[-1,-1,1,1,2],[2,-1,2,0,4]]);
 assert.deepEqual(continuedFraction(-0,3),[[0,0,1,0,3]]);
 for(const a of [[1,0],[1,-1],[1e6+1,1],[1.1,1],[true,1]])assert.throws(()=>continuedFraction(...a));
 for(const a of [[[1,2],[2,4]],[[10001,0],[0,1]],[[1.5,0],[0,1]],[[true,0],[0,1]],[Array(2),[0,1]]])assert.throws(()=>reduceLattice(...a));
 assert.equal(reduceLattice([2,0],[1,2]).steps,0);
 assert.deepEqual(reduceLattice([-0,1],[1,-0]).reciprocalNumerators,[[0,1],[1,0]]);
});
