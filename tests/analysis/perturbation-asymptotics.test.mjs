import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {avoidedCrossingCertificate,laplaceEndpointCertificate} from '../../js/analysis/index.js';
const ints=s=>s.split(',').map(Number);
const aKeys=['coefficientDenominator','denominator','sum','next','lower','upper','residualNumerator','residualDenominator','positiveLevelLower','positiveLevelUpper'];
const lKeys=['denominator','sum','next','lower','upper','nextRatioNumerator','nextRatioDenominator'];
test('exact perturbation and endpoint fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/perturbation-asymptotics.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,230);
 for(const line of lines){const [type,args,a,b,c]=line.split('|');if(type==='A'){
  const r=avoidedCrossingCertificate(...ints(args));assert.deepEqual(r.coefficients,ints(a));assert.deepEqual(r.terms,ints(b));assert.deepEqual(aKeys.map(k=>r[k]),ints(c));
 }else if(type==='L'){const r=laplaceEndpointCertificate(...ints(args));assert.deepEqual(r.rows.flat(),ints(a));assert.deepEqual(lKeys.map(k=>r[k]),ints(b));}else assert.fail(type);}
});
test('bounded domains and distinct convergent/asymptotic behavior',()=>{
 for(const v of [[0,0,0],[-1,0,0],[17,0,0],[1,-1,0],[1,9,0],[1,0,5],[1,0,-1],[true,0,0],[1,.5,0],[1,0,NaN],[Infinity,0,0]])assert.throws(()=>avoidedCrossingCertificate(...v),RangeError);
 for(const v of [[0,0],[33,0],[1,-1],[1,9],[true,0],[1,.5],[NaN,1]])assert.throws(()=>laplaceEndpointCertificate(...v),RangeError);
 for(let i=0;i<=8;i++)for(let n=0;n<4;n++){const a=avoidedCrossingCertificate(1,i,n),b=avoidedCrossingCertificate(1,i,n+1);assert.equal(b.sum,a.sum+a.next);assert.ok(b.lower>=a.lower&&b.upper<=a.upper);}
 const a=laplaceEndpointCertificate(1,8);assert.equal(a.next,40320);assert.ok(a.upper-a.lower>1);assert.equal(a.nextRatioNumerator,9);assert.equal(a.nextRatioDenominator,1);
 assert.equal(avoidedCrossingCertificate(16,0,4).positiveLevelLower,16*8388608);
});
