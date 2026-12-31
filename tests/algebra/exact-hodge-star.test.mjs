import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {hodgeStar,hodgeMetricPairing,hodgeFourDecompose} from '../../js/algebra/exact-hodge-star.js';
const rows=readFileSync(new URL('../fixtures/exact-hodge-star.tsv',import.meta.url),'utf8').trim().split('\n'),vals=s=>s.split(',').map(Number);
test('independent exact determinant and projection fixtures',()=>{
 for(const l of rows){const f=l.split('|');
 if(f[0]==='s'){const sig=vals(f[1]),o=+f[2],k=+f[3],a=vals(f[4]),b=vals(f[5]),v=hodgeStar(sig,o,k,a),p=hodgeMetricPairing(sig,o,k,a,b);
 assert.deepEqual(v.star,vals(f[6]),l);assert.deepEqual(v.starSquared,vals(f[7]));assert.equal(v.starSquaredSign,+f[8]);assert.equal(p.metricInner,+f[9]);assert.equal(p.wedgeTop,+f[10]);assert.equal(p.expectedTop,+f[10]);assert.deepEqual(v.basis.map(z=>[z.mask,z.complement,z.sign,z.metricSign]),f[11].split(';').map(vals));assert.ok(p.wedgeProduct.slice(0,-1).every(x=>x===0));assert.ok(v.certificateValid&&p.certificateValid);
 }else{const v=hodgeFourDecompose(+f[1],vals(f[2]));assert.deepEqual(v.star,vals(f[3]));assert.deepEqual(v.selfDualNumerator,vals(f[4]));assert.deepEqual(v.antiSelfDualNumerator,vals(f[5]));assert.equal(v.normSquared,+f[6]);assert.equal(v.selfNormNumerator,+f[7]);assert.equal(v.antiNormNumerator,+f[8]);assert.equal(v.denominator,2);assert.equal(v.normDenominator,4);assert.equal(v.dotNumerators,0);assert.ok(v.certificateValid);}
 }
});
test('Lorentz sign, orientation reversal and domain refusals',()=>{
 const a=Array(16).fill(0);a[3]=1;
 assert.equal(hodgeStar([-1,1,1,1],1,2,a).starSquaredSign,-1);assert.equal(hodgeStar([-1,1,1,1],1,2,a).star[12],-1);assert.equal(hodgeStar([-1,1,1,1],-1,2,a).star[12],1);
 assert.equal(hodgeMetricPairing([-1,1,1,1],-1,2,a,a).wedgeTop,1);
 const b=[0,1,0,0];for(const f of [()=>hodgeStar([],1,0,[1]),()=>hodgeStar([0,1],1,1,b),()=>hodgeStar([1,1],0,1,b),()=>hodgeStar([1,1],1,3,b),()=>hodgeStar([1,1],1,0,b),()=>hodgeStar([1,1],1,1,[0,17,0,0]),()=>hodgeStar([1,1],1,1,Array(4)),()=>hodgeFourDecompose(1,b)])assert.throws(f);
});
