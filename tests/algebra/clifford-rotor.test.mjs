import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {cliffordRotor} from '../../js/algebra/sl2-clifford.js';
const vec=x=>x.split(',').map(Number),flat=x=>x.flat(Infinity).join(',');
const enc=q=>[flat(q.raw),q.denominator,flat(q.matrixNumerator),flat(q.actionNumerator),flat(q.inverseRaw),flat(q.inverseMatrixNumerator)].join('|');
test('independent exact rotor matrix and composition fixtures',()=>{
 const rows=readFileSync(new URL('../fixtures/clifford-rotor.tsv',import.meta.url),'utf8').trim().split('\n');assert.equal(rows.length,120);
 for(const line of rows){const [a,v,b,e]=line.split('\t'),q=cliffordRotor(vec(a),vec(v),b==='-'?null:vec(b));
 assert.equal(enc(q.first)+(q.composition?'|'+enc(q.composition.after)+'|'+enc(q.composition.combined):''),e);
 assert.deepEqual(cliffordRotor(vec(a).map(x=>-x),vec(v)).first.matrixNumerator,q.first.matrixNumerator);}
});
test('rotor guard and signed representatives',()=>{const q=[1,0,0,0],v=[1,2,3];for(const args of [[[0,0,0,0],v],[q,[1,2]],[q,v,[0,0,0,0]],[q,v,[1,0,0,17]],[[1,0,0,true],v],[Array(4),v],[[1,0,0,0.5],v]])assert.throws(()=>cliffordRotor(...args),RangeError);
assert.deepEqual(cliffordRotor([1,0,0,1],[1,0,0]).first.actionNumerator,[0,2,0]);});
