import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {affineUniformLaw as A,uniformMeanLaw as L,uniformMeanTail as T,seededUniformTrace as S,uniformMeanExperiment as E} from '../../js/probability/index.js';
const close=(a,b)=>{if(b==='-'){assert.equal(a,null);return;}b=Number(b);assert.ok(a!==null&&Math.abs(a-b)<=3e-12*Math.max(Math.abs(b),1e-300),[a,b].join(' != '));};
const frac=(a,b)=>assert.equal(a===null?'-':a.join('/'),b);
const ints=s=>s==='-'?[]:s.split(':').map(Number);
test('exact convolution, affine and deterministic midpoint references',()=>{
 for(const line of readFileSync(new URL('../fixtures/uniform-convergence.txt',import.meta.url),'utf8').trim().split('\n')){
  const [k,raw,out]=line.split('|'),a=raw.split(','),b=out.split(',');let r;
  if(k==='L'){r=L(...a.map(Number));for(const [i,key] of ['cdfExact','survivalExact','pdfExact','varianceExact'].entries())frac(r[key],b[i]);close(r.normal.cdf,b[4]);close(r.normal.survival,b[5]);}
  else if(k==='A'){r=A(...a.map(Number));for(const [i,key] of ['pdf','cdf','survival','mean','variance','quantile'].entries())close(r[key],b[i]);for(const [i,key] of ['quantileInteriorResolved','cdfEndpointRounded','survivalEndpointRounded'].entries())assert.equal(r[key],b[i+6]==='1');}
  else if(k==='T'){r=T(Number(a[0]),Number(a[1]),Number(a[2]),a[3]);for(const [i,key] of ['varianceExact','chebyshevExact','tailExact'].entries())frac(r[key],b[i]);}
  else if(k==='S'){r=S(...a.map(Number));assert.equal(r.seed,Number(b[0]));assert.deepEqual(r.numerators,ints(b[1]));assert.deepEqual(r.prefixNumerators,ints(b[2]));}
  else if(k==='E'){r=E(...a.slice(0,5).map(Number),a[5]);assert.equal(r.seed,Number(b[0]));assert.equal(r.hits,Number(b[1]));assert.equal(r.draws,Number(b[2]));frac(r.idealCdfExact,b[3]);assert.deepEqual(r.meanNumerators,ints(b[4]));}
  else assert.fail(k)
 }
});
test('strict guards, split replay and copied scale',()=>{
 const all=S(42,100),a=S(42,37),b=S(a.seed,63);assert.deepEqual([...a.numerators,...b.numerators],all.numerators);assert.equal(b.seed,all.seed);
 const e=E(42,64,12,1,2,'copied'),f=E(42,1,12,1,2,'fresh');assert.equal(e.seed,f.seed);assert.deepEqual(e.meanNumerators,f.meanNumerators.map(x=>64*x));assert.equal(e.idealVariance,1/12);assert.equal(e.normal,null);
 assert.equal(E(1,512,32,0,1).normal.cdf,null);
 assert.equal(A(1,1+Number.EPSILON,1,.5).quantileInteriorResolved,false);
 for(const bad of [()=>A(1,1,0,.5),()=>A(0,1,0,1e-91),()=>A(0,1,1e-91,.5),()=>L(11,1,2),()=>L(10,1,65),()=>T(3,0,1),()=>T(3,1,2,'bad'),()=>S(-1,2),()=>S(1,4097),()=>E(1,512,33,1,2),()=>E(1,2,2,3,2)])assert.throws(bad);
});
