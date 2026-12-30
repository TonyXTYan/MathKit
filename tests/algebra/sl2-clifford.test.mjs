import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {sl2Representation as R,sl2TensorDecomposition as T,cliffordProduct as C} from '../../js/algebra/index.js';
const csv=a=>a.join(','),mat=a=>a.map(csv).join(';'),towers=s=>s.map(v=>v.highestWeight+','+v.casimir+':'+v.tower.map(mat).join('~')).join('/');
const rr=r=>[String(r.highestWeight),String(r.dimension),csv(r.weights),csv(r.raising),csv(r.lowering),csv(r.metricDiagonal),csv(r.commutatorDiagonal),csv(r.casimirDiagonal)];
const tr=r=>[String(r.dimension),towers(r.summands)];
const cr=r=>[...['product','reverseA','reverseB','reverseProduct','normA','normB'].map(k=>csv(r[k])),r.pauliRepresentation===null?'null':['left','right','product','matrixProduct'].map(k=>mat(r.pauliRepresentation[k])).join('/')];
const ints=s=>s.split(',').map(Number);
test('122 exact independent SymPy and word fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/sl2-clifford.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,122);
 for(const line of lines){const f=line.split('|');if(f[0]==='R')assert.deepEqual(rr(R(Number(f[1]))),f.slice(2));else if(f[0]==='T')assert.deepEqual(tr(T(Number(f[1]),Number(f[2]))),f.slice(3));else assert.deepEqual(cr(C(ints(f[1]),ints(f[2]),ints(f[3]))),f.slice(4));}
});
test('bounds, spin half and Clifford orientation',()=>{
 for(const m of [-1,13,NaN,1.5,true])assert.throws(()=>R(m),RangeError);
 for(const m of [-1,7,Infinity,true])assert.throws(()=>T(m,1),RangeError);
 for(const sig of [[],[0],[true],[2],[1,1,1,1,1]])assert.throws(()=>C(sig,[0,0],[0,0]),RangeError);
 assert.throws(()=>C([1],[0,17],[0,0]),RangeError);assert.throws(()=>C([1],[0,true],[0,0]),RangeError);assert.throws(()=>C([1,1],[0,0],[0,0]),RangeError);
 assert.deepEqual(R(1).weights,[1,-1]);
 assert.deepEqual(T(1,1).summands.map(s=>s.highestWeight),[2,0]);
 assert.deepEqual(C([-1],[0,1],[0,1]).product,[-1,0]);
 assert.deepEqual(C([1,1],[0,1,0,0],[0,0,1,0]).product,[0,0,0,1]);
 assert.deepEqual(C([1,1],[0,0,1,0],[0,1,0,0]).product,[0,0,0,-1]);
});
