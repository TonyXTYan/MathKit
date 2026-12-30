import assert from 'node:assert/strict';
import test from 'node:test';
import fs from 'node:fs';
import {orthogonalCoefficients, orthogonalJet, orthogonalNormSquared, orthogonalMode} from '@tonyxtyan/mathkit/special-functions';
test('bounded Hermite and Laguerre exact coefficients and independent jets/modes',()=>{
  const rows=fs.readFileSync(new URL('./orthogonal-fixtures.tsv',import.meta.url),'utf8').trim().split('\n');
  for(const row of rows){
    const [f,ns,xs,cs,...rest]=row.split('\t'),n=+ns,x=+xs;
    const [v,d,d2,t0,t1,t2,norm,mode,mt]=rest.map(Number);
    assert.deepEqual(orthogonalCoefficients(f,n),cs.split(',').map(Number));
    const got=orthogonalJet(f,n,x);
    [v,d,d2].forEach((want,i)=>assert.ok(Math.abs(got[i]-want)<=[t0,t1,t2][i],row));
    assert.ok(Math.abs(orthogonalNormSquared(f,n)-norm)<=2e-15*norm);
    assert.ok(Math.abs(orthogonalMode(f,n,x)-mode)<=mt);
  }
});
test('orthogonal polynomial domains and orders',()=>{
  for (const f of ['hermite','laguerre']){
    for (const n of [-1,13,1.5,NaN,true,'1']) assert.throws(()=>orthogonalJet(f,n,1),RangeError);
    for (const x of [Infinity,NaN,true,'1',33,-9]) assert.throws(()=>orthogonalJet(f,2,x),RangeError);
  }
  assert.throws(()=>orthogonalJet('laguerre',2,-Number.MIN_VALUE),RangeError);
  assert.throws(()=>orthogonalCoefficients('unknown',2),RangeError);
});
