import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {analyseFiniteStatement,checkFiniteCertificate} from '../../js/combinatorics-order-logic/index.js';
const fixtures=readFileSync(new URL('../logic-fixtures.tsv',import.meta.url),'utf8').trimEnd().split('\n').map(s=>s.split('\t'));
test('bounded controlled English: shared golden truths, notation, Lean and round-trip',()=>{
  for(const [status,source,notation,lean] of fixtures){
    if(status==='invalid'){assert.throws(()=>analyseFiniteStatement(source),RangeError,source);continue;}
    const a=analyseFiniteStatement(source);
    assert.equal(a.certificate.truth,status==='true',source);
    assert.equal(a.notation,notation);assert.equal(a.lean,lean);
    assert.deepEqual(analyseFiniteStatement(a.english).ast,a.ast);
    assert.equal(checkFiniteCertificate(source,a.certificate),true);
  }
});
test('quantifier certificates include actual exhaustive cases, reject forged evidence',()=>{
  const source='for every x in {1,2}: x is less than 2';
  const c=analyseFiniteStatement(source).certificate;
  assert.deepEqual(c,{truth:false,variable:'x',cases:[{value:1,proof:{truth:true,operands:[1,2]}},{value:2,proof:{truth:false,operands:[2,2]}}]});
  const sparse=structuredClone(c);sparse.cases.length=3;
  for(const bad of [
    sparse,
    Object.assign(new (class Forged {})(),c),
    {...c,cases:Object.assign(new (class ForeignArray extends Array {})(),c.cases)},
    {...c,truth:true},
    {...c,cases:[...c.cases.slice(0,1),{...c.cases[1],value:3}]},
    {...c,cases:c.cases.slice(0,1)},
    {...c,cases:[...c.cases].reverse()},
    {...c,cases:[...c.cases.slice(0,1),{value:2,proof:{truth:false,operands:[1,2]}}]}
  ])assert.equal(checkFiniteCertificate(source,bad),false);
});
test('resource and lexical bounds',()=>{
  for(const s of [' '.repeat(2049)+'1 equals 1','1 equals 1\u00a0','not ('.repeat(13)+'1 equals 1'+')'.repeat(13),'',null,12,'1 equals 1\u000b']){
    assert.throws(()=>analyseFiniteStatement(s),RangeError);
  }
  assert.equal(analyseFiniteStatement('for every x\nin {-2, 0}: x is at most 0').certificate.truth,true);
});
function signature(c){
  const t=Number(c.truth);
  if(c.operands)return 'A'+t+':'+c.operands.join(',');
  if(c.cases)return 'Q'+t+':'+c.variable+'['+c.cases.map(z=>z.value+':'+signature(z.proof)).join(',')+']';
  return 'C'+t+'['+c.children.map(signature).join(',')+']';
}
test('full certificate agrees with independent SymPy expansion',()=>{
  for(const line of readFileSync(new URL('../logic-oracle.tsv',import.meta.url),'utf8').trimEnd().split('\n')){
    const [t,source,sig]=line.split('\t');const c=analyseFiniteStatement(source).certificate;
    assert.equal(c.truth,t==='true');assert.equal(signature(c),sig);
  }
});

test('Lean examples stay byte-for-byte aligned with rendered golden expressions',()=>{
  const source=readFileSync(new URL('../../lean/FiniteLogicExamples.lean',import.meta.url),'utf8');
  const lines=source.split('\n').filter(x=>x.startsWith('example : '));
  assert.deepEqual(lines,fixtures.filter(x=>x[0]!=='invalid').map(([truth,s])=>'example : '+analyseFiniteStatement(s).lean+' = '+truth+' := by decide'));
});
