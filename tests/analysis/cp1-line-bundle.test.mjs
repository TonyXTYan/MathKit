import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {cp1ChartCertificate,cp1ClutchingCertificate} from '../../js/analysis/index.js';
const ints=s=>s.split(',').map(Number),local=['metric','connection','curvature','capFlux','complementFlux'],ov=['point','derivative','jacobianDet','metric','connection','pulledConnection','gaugeDifference','curvature'];
test('exact CP1 metric/gauge and clutching fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/cp1-line-bundle.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,248);
 for(const line of lines){const [type,a,b,c,d]=line.split('|');
  if(type==='C'){const r=cp1ChartCertificate(...ints(a));assert.deepEqual([...local.flatMap(k=>r[k]),r.chernNumber,r.gaussianCurvature],ints(b));if(c==='-')assert.equal(r.overlap,null);else assert.deepEqual(ov.flatMap(k=>r.overlap[k]),ints(c));}
  else if(type==='W'){const r=cp1ClutchingCertificate(...ints(a));assert.deepEqual(r.phases,ints(b));assert.deepEqual(r.increments,ints(c));assert.deepEqual([r.denominator,r.degree],ints(d));}else assert.fail(type);
 }
});
test('strict bounds, origin chart and anti-alias guard',()=>{
 for(const a of [[9,0,1,1],[0,-9,1,1],[0,0,0,1],[0,0,9,1],[0,0,1,5],[true,0,1,0],[0,0,.5,0],[0,0,1,NaN]])assert.throws(()=>cp1ChartCertificate(...a),RangeError);
 for(const a of [[5,16,1],[1,2,1],[1,33,1],[1,16,0],[1,16,2],[2,4,1],[-2,4,-1],[4,7,1],[0,3,true],[0,3.5,1]])assert.throws(()=>cp1ClutchingCertificate(...a),RangeError);
 const r=cp1ChartCertificate(0,0,1,-4);assert.equal(r.overlap,null);assert.deepEqual(r.metric,[1,1]);assert.deepEqual(r.capFlux,[0,1]);assert.deepEqual(r.complementFlux,[-4,1]);
 for(let k=-4;k<=4;k++){const a=cp1ChartCertificate(1,0,1,k),c=cp1ClutchingCertificate(k,9,1),r=cp1ClutchingCertificate(k,9,-1);assert.equal(a.chernNumber,c.degree);assert.equal(r.degree,-c.degree||0);assert.ok(c.increments.every(x=>x===k));}
 const p=cp1ChartCertificate(1,2,3,3),q=cp1ChartCertificate(2,4,6,3);assert.equal(p.metric[0]*q.metric[1],p.metric[1]*q.metric[0]);
});
