import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {dyadicIncrementCertificate,pairedGbmDyadic,dyadicImportanceEstimate} from '../../js/analysis/index.js';
const seq=s=>s.split(',').map(Number),fixture=n=>readFileSync(new URL('../fixtures/'+n,import.meta.url),'utf8').trim().split('\n');
const close=(a,b)=>b===null?assert.equal(a,null):assert.ok(Math.abs(a-b)<=Math.max(Number.MIN_VALUE,Math.abs(b)*5e-12),`${a} vs ${b}`);
function checkTrace(g,p,v){assert.deepEqual(g.path,p);assert.deepEqual([g.quadraticVariation,g.leftIntegral,g.rightIntegral,g.twiceMidpointIntegral],v);assert.equal(2*g.leftIntegral+g.quadraticVariation,p.at(-1)**2);assert.equal(g.rightIntegral-g.leftIntegral,g.quadraticVariation);}
test('exact dyadic Ito and coarse path certificates',()=>{
  const lines=fixture('dyadic-increments.tsv');assert.equal(lines.length,72);
  for(const line of lines){const [d,b,p,q,v,w]=line.split('\t'),g=dyadicIncrementCertificate(seq(d),Number(b));checkTrace(g.fine,seq(p),seq(v));checkTrace(g.coarse,seq(q),seq(w));assert.equal(g.fine.path.at(-1),g.coarse.path.at(-1));}
  const g=dyadicIncrementCertificate(Array(4096).fill(8192),4096);assert.equal(g.coarse.path.at(-1),33554432);assert.equal(g.coarse.quadraticVariation,33554432**2);assert.equal(g.fine.twiceMidpointIntegral,g.coarse.twiceMidpointIntegral);
});
test('paired Euler/Milstein GBM and independent exact Fraction traces',()=>{
  const lines=fixture('paired-gbm.tsv');assert.equal(lines.length,70);
  for(const line of lines){const [p,d,fe,fm,ce,cm,z]=line.split('\t'),[x,m,s,t,b]=seq(p),g=pairedGbmDyadic(x,m,s,t,seq(d),b),want=seq(z);
    for(const [a,w] of [[g.fine.euler,seq(fe)],[g.fine.milstein,seq(fm)],[g.coarse.euler,seq(ce)],[g.coarse.milstein,seq(cm)]]){assert.equal(a.length,w.length);a.forEach((v,i)=>close(v,w[i]));}
    close(g.exactFinal,want[0]);assert.deepEqual([g.time,g.terminalBrownian,g.logGrowth],want.slice(1));
  }
});
test('exact importance ratios and centered variance',()=>{
  const lines=fixture('dyadic-importance.tsv');assert.equal(lines.length,77);
  for(const line of lines){const [y,w,o,s,e,m,v,se]=line.split('\t'),g=dyadicImportanceEstimate(seq(y),seq(w));assert.deepEqual([g.ordinary,g.selfNormalized,g.effectiveSize,g.meanWeight],[seq(o),s==='-'?null:seq(s),e==='-'?null:seq(e),seq(m)]);close(g.sampleVariance,v==='-'?null:Number(v));close(g.standardError,se==='-'?null:Number(se));}
});
test('shape/range/underflow guards',()=>{
  for(const a of [[],[8193],[-8193],[true],[.5],Array(1),Array(4097).fill(0)])assert.throws(()=>dyadicIncrementCertificate(a,1),RangeError);
  for(const b of [0,3,5,1.5,true])assert.throws(()=>dyadicIncrementCertificate([0,1,2,3],b),RangeError);
  for(const a of [[-1,0,0,1],[1000001,0,0,1],[1,2049,0,1],[1,0,-1,1],[1,0,2049,1],[1,0,0,0],[1,0,0,1025],[true,0,0,1]])assert.throws(()=>pairedGbmDyadic(...a,[0],1),RangeError);
  assert.throws(()=>pairedGbmDyadic(1024,0,0,1024,Array(65).fill(0),1),RangeError);
  assert.throws(()=>pairedGbmDyadic(1024,0,2048,1,Array(512).fill(8192),1),RangeError);
  assert.throws(()=>pairedGbmDyadic(1024,0,2048,1,Array(512).fill(-8192),1),RangeError);
  assert.throws(()=>pairedGbmDyadic(1024,0,2048,1,[...Array(256).fill(8192),...Array(256).fill(-8192)],256),RangeError);
  assert.throws(()=>pairedGbmDyadic(1024,-2047,0,512,Array(128).fill(0),1),RangeError);
  for(const [y,w] of [[[],[]],[[0],[0,1]],[[8193],[1]],[[0],[-1]],[[0],[8193]],[[true],[1]],[[0],[true]],[[0.5],[1]],[Array(129).fill(0),Array(129).fill(1)]])assert.throws(()=>dyadicImportanceEstimate(y,w),RangeError);
  const e=dyadicImportanceEstimate([8192,8192,8191],[8192,8192,8192]);assert.ok(e.sampleVariance>0);
  assert.equal(pairedGbmDyadic(1024,0,1024,1024,[-1024,1024],2).fine.euler[1],0);
});
