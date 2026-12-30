import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {formalWickCertificate,gaussianChainCertificate} from '../../js/analysis/index.js';
const ints=s=>s==='-'?[]:s.split(',').map(Number);
const rows=(s,n)=>{const a=ints(s);return Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));};
test('exact Wick and Gaussian chain fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/gaussian-wick.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,195);
 for(const line of lines){const [type,p,a,b,c,d,e,f,g]=line.split('|');
  if(type==='W'){const r=formalWickCertificate(rows(a,Number(p)),ints(b));assert.deepEqual([r.momentNumerator,r.pairingCount],ints(c));assert.deepEqual(r.branches,rows(d,5));}
  else if(type==='G'){const q=ints(a),r=gaussianChainCertificate(Number(p),q,ints(b));assert.deepEqual(r.continuants,ints(c));assert.deepEqual(r.precision,rows(d,q.length));assert.deepEqual(r.inverseNumerators,rows(e,q.length));assert.deepEqual([r.determinant,r.twiceAction,...r.normalizationSquared,r.momentNumerator,r.pairingCount,r.momentDenominator],ints(f));assert.deepEqual(r.branches,rows(g,5));}
  else assert.fail(type);
 }
});
test('domain, repeated positions and non-PSD formal scope',()=>{
 for(const [c,l] of [[[],[]],[[[1,0]],[]],[[[1,2],[1,1]],[]],[[[9]],[0]],[[[true]],[]],[[[1]],[1]],[[[1]],[0.5]],[[[1]],Array(11).fill(0)],[[[1]],[NaN]]])assert.throws(()=>formalWickCertificate(c,l),RangeError);
 for(const a of [[-1,[1],[]],[5,[1],[]],[0,[],[]],[0,Array(9).fill(0),[]],[0,[9],[]],[0,[true],[]],[0,[1],[1]],[0,[1],[0,0,0,0,0]],[0,[1],[false]],[0,[NaN],[]]])assert.throws(()=>gaussianChainCertificate(...a),RangeError);
 const r=formalWickCertificate([[-8]],Array(10).fill(0));assert.equal(r.pairingCount,945);assert.equal(r.momentNumerator,-945*8**5);
 assert.deepEqual(formalWickCertificate([[1]],[]),{momentNumerator:1,pairingCount:1,branches:[]});
 assert.equal(formalWickCertificate([[1]],[0]).pairingCount,0);
 const g=gaussianChainCertificate(0,[1],[0,0]);assert.equal(g.twiceAction,2);assert.equal(g.momentNumerator,1);assert.equal(g.momentDenominator,2);
});
