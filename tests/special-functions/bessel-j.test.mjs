import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {besselJJet,besselSeriesCoefficients,besselPositiveZeros} from '../../js/special-functions/bessel-j.js';
const nums=s=>s.split(',').map(Number);
const close=(a,b,t=2e-12)=>assert.ok(Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),`${a} != ${b}`);
test('Independent Bessel J coefficients, jets and numerical root brackets',()=>{
 for(let k=1;k<=5;k++)for(const line of readFileSync(new URL(`./bessel-j-fixtures-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const f=line.split('|'),n=+f[1];
 if(f[0]==='c'){const r=besselSeriesCoefficients(n,12);assert.equal(r.leadingNumerator,f[2]);assert.equal(r.leadingDenominator,f[3]);assert.deepEqual(r.coefficients,f[4].split(',').map((v,j)=>[v,f[5].split(',')[j]]));}
 else if(f[0]==='j'){const x=+f[2],r=besselJJet(n,x),z=[r.value,r.derivative,r.secondDerivative],w=nums(f[3]);z.forEach((v,j)=>{if(Math.abs(x)>0&&Math.abs(x)<1e-3&&w[j]!==0)assert.ok(Math.abs(v-w[j])<=2e-12*Math.abs(w[j]));else close(v,w[j]);assert.ok(r.absoluteRoundoffIndicators[j]>=0);if(r.relativeResolved[j]&&w[j]!==0)assert.equal(Math.sign(v),Math.sign(w[j]));});}
 else{const r=besselPositiveZeros(n,3),z=nums(f[2]),w=nums(f[3]);assert.equal(r.status,'complete-scan');r.modes.forEach((m,j)=>{close(m.root,z[j]);close(m.radialNormAtRootEstimate,w[j]);assert.ok(m.certificateValid&&m.scanBracket[0]<z[j]&&z[j]<m.scanBracket[1]);assert.ok(m.refinedValues[0]*m.refinedValues[1]<0);assert.ok(m.refinedBracket[0]<=m.root&&m.root<=m.refinedBracket[1]);});}
 }
});
test('Domain, recurrence, sign and diagnostic boundaries',()=>{
 for(const [n,x] of [[17,2],[-17,2],[1.5,1],[0,40.00000000000001],[1,Number.MIN_VALUE],[0,NaN],[0,true]])assert.throws(()=>besselJJet(n,x));
 for(const q of [0,13,1.5])assert.throws(()=>besselSeriesCoefficients(2,q));
 for(const q of [0,4,1.5])assert.throws(()=>besselPositiveZeros(2,q));
 for(let n=-15;n<=15;n++)for(const x of [.25,3,8,20,39]){
 const a=besselJJet(n,x),p=besselJJet(n-1,x),q=besselJJet(n+1,x);
 close(p.value-q.value,2*a.derivative);close(x*x*a.secondDerivative+x*a.derivative+(x*x-n*n)*a.value,0,2e-10);
 if(a.method==='periodic-quadrature'){assert.equal(a.samples,256);assert.ok(a.comparison.every(v=>v<1e-12));}else assert.equal(a.terms,97);
 assert.ok(a.analyticTailLogBounds.every(v=>v<0));
 }
 assert.equal(besselJJet(16,2**-50).relativeResolved[0],true);
});
