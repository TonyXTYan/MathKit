import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import * as m from '@tonyxtyan/mathkit/analysis';
test('independent exact polynomial distributions and finite Haar basis',()=>{
  for(const line of fs.readFileSync(new URL('./distribution-haar-fixtures.tsv',import.meta.url),'utf8').trim().split('\n')){
    const [op,args,want]=line.split('\t'),a=args.split(',').map(Number),w=want.split(',').map(BigInt);
    let got;
    if(op==='delta')got=m.polynomialDeltaPair(a.slice(3),a[0],a[1],a[2]);
    else if(op==='box'){const r=m.polynomialBoxPair(a.slice(4),a[0],a[1],a[2],a[3]);got=[...r.pair,...r.delta,...r.error,...r.bound];}
    else if(op==='jump'){const r=m.polynomialWeakJump(a.slice(6),...a.slice(0,6));got=[...r.negativeIntegral,...r.jump,...r.boundary];}
    else if(op==='haar'){const c=m.finiteHaarAnalyze(a);got=[...c,m.finiteHaarEnergy(c),...m.finiteHaarSynthesize(c).valuesScaled];}
    else if(op==='threshold'){const r=m.finiteHaarThreshold(a.slice(1),a[0]);got=[...r.coefficients,r.removed,r.removedEnergy,...m.finiteHaarSynthesize(r.coefficients).valuesScaled];}
    else {const r=m.finiteHaarSynthesize(a);got=[r.scale,...r.valuesScaled,m.finiteHaarEnergy(a)];}
    assert.deepEqual(got.map(BigInt),w,line.slice(0,200));
  }
});
test('strict domains, derivative signs, explicit boundary and threshold ties',()=>{
  assert.deepEqual(m.polynomialDeltaPair([0,1],0,1,1),[-1n,1n]);
  assert.deepEqual(m.polynomialBoxPair([0,0,1],0,1,2),{pair:[1n,12n],delta:[0n,1n],error:[1n,12n],bound:[1n,12n]});
  assert.deepEqual(m.polynomialWeakJump([1],-1,0,1,1,0,1),{negativeIntegral:[0n,1n],jump:[1n,1n],boundary:[-1n,1n]});
  assert.deepEqual(m.finiteHaarThreshold([0,2,0,0],1),{coefficients:[0,2,0,0],removed:0,removedEnergy:0n});
  assert.deepEqual(m.finiteHaarSynthesize([1,0]),{scale:2,valuesScaled:[1,1]});
  for(const f of [()=>m.polynomialDeltaPair([],0,1),()=>m.polynomialDeltaPair([1001],0,1),()=>m.polynomialDeltaPair([1],0,0),()=>m.polynomialDeltaPair([1],5,1),()=>m.polynomialDeltaPair([1],0,1,7),()=>m.polynomialBoxPair([1],0,0,1),()=>m.polynomialBoxPair([1],0,2,1),()=>m.polynomialWeakJump([0],0,0,1,1,0,1),()=>m.finiteHaarAnalyze([1,2,3]),()=>m.finiteHaarAnalyze([1.5]),()=>m.finiteHaarAnalyze([1000001]),()=>m.finiteHaarSynthesize([0,2000001]),()=>m.finiteHaarThreshold([1],-1),()=>m.finiteHaarThreshold([1],32000001)])assert.throws(f,RangeError);
});
