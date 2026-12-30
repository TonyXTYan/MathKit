import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {isingDecimationCertificate,projectiveCrossRatioCertificate,twoPointWeightCertificate} from '../../js/analysis/index.js';
const ints=s=>s.split(',').map(Number);
const rows=(s,n)=>{const a=ints(s);return Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));};
test('exact decimation and projective fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/scale-conformal.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,264);
 for(const line of lines){const [type,a,b,c,d]=line.split('|');if(type==='R'){
  const r=isingDecimationCertificate(...ints(a));assert.deepEqual(r.rows,rows(b,10));assert.deepEqual(r.fixedPoints,rows(c,4));
 }else if(type==='C'){const r=projectiveCrossRatioCertificate(ints(a),rows(b,2));assert.deepEqual(r.transformed,rows(c,2));assert.deepEqual([r.determinant,...r.wedgeProducts,...r.transformedWedges,...r.ratio,...r.transformedRatio],ints(d));}
 else if(type==='T'){const [x,y]=rows(b,2),r=twoPointWeightCertificate(ints(a),x,y);assert.deepEqual(r.transformed,rows(c,2));assert.deepEqual([r.determinant,...r.correlator,...r.transformedCorrelator,...r.derivatives.flat(),...r.weighted],ints(d));}else assert.fail(type);}
});
test('guards, infinity and scale linearization',()=>{
 for(const a of [[1,0,0],[1,9,0],[9,8,0],[-9,8,0],[1,1,4],[1,1,-1],[true,1,0],[1,1,.5],[NaN,1,0]])assert.throws(()=>isingDecimationCertificate(...a),RangeError);
 const id=[1,0,0,1],p=[[1,0],[0,1],[1,1],[2,1]];
 for(const [m,q] of [[[1,2,2,4],p],[id,[[0,0],...p.slice(1)]],[id,[[1,0],[2,0],...p.slice(2)]],[id,p.slice(1)],[[5,0,0,1],p],[id,[[true,1],...p.slice(1)]]])assert.throws(()=>projectiveCrossRatioCertificate(m,q),RangeError);
 for(const a of [[id,[1,0],[1,1]],[[0,1,1,0],[0,1],[1,1]],[id,[1,1],[2,2]],[[1,1,1,1],[1,1],[2,1]],[id,[0,0],[1,1]]])assert.throws(()=>twoPointWeightCertificate(...a),RangeError);
 const r=projectiveCrossRatioCertificate([0,1,1,0],p);assert.deepEqual(r.transformed[1],[1,0]);assert.equal(r.ratio[0]*r.transformedRatio[1],r.ratio[1]*r.transformedRatio[0]);
 const neg=isingDecimationCertificate(-1,2,3);assert.equal(neg.rows[1][1],1);assert.equal(neg.rows[3][8],-8);assert.equal(neg.rows[3][9],128);
 const lim=isingDecimationCertificate(1,1,3);assert.equal(lim.rows[3][8],8);
});
