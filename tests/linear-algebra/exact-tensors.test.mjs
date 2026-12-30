import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import * as t from '../../js/linear-algebra/index.js';
const parse=s=>s.split(';').map(r=>r.split(',').map(Number));
test('exact tensor/operator shared SymPy fixtures',()=>{
  for(const line of readFileSync(new URL('../fixtures/exact-tensors.tsv',import.meta.url),'utf8').trim().split('\n')){
    const [op,aa,bb,scale,want]=line.split('|'),a=parse(aa);
    let got;
    if(op==='contract')got=t.exactTensorContract(a,parse(bb));
    if(op==='kron')got=t.exactTensorKronecker(a,parse(bb));
    if(op==='commutator'){const r=t.exactOperatorCommutator(a,parse(bb));got=[r.matrix,r.traceA,r.traceB];}
    if(op==='reduction'){const r=t.exactBipartiteReduction(a);got=[r.left,r.right,r.denominator,r.purityNumerator,r.purityDenominator];}
    if(op==='channel'){const r=t.exactRealKrausChannel(a,bb.split('!').map(parse),+scale);got=[r.completeness,r.factors,r.out,r.denominator]; assert.equal(r.out.reduce((s,r,i)=>s+r[i],0),r.denominator);}
    assert.equal(got.flat(Infinity).join(','),want,op);
  }
});
test('matrix shape and exact-domain rejections',()=>{
 for(const a of [[],[[1],[1,2]],[[true]],[[NaN]],[[17]],[[0.5]],Array(9).fill([1]),[[,1]]]) assert.throws(()=>t.exactBipartiteReduction(a),RangeError);
 assert.throws(()=>t.exactBipartiteReduction([[0]]));
 assert.throws(()=>t.exactTensorContract([[1,2]],[[1]]));
 assert.throws(()=>t.exactOperatorCommutator([[1,2]],[[1,2]]));
 assert.throws(()=>t.exactRealKrausChannel([[1]],[[[1]]],2));
 assert.throws(()=>t.exactRealKrausChannel([[1]],[[[1]],[[1],[0]]],2));
});
