import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync,readdirSync} from 'node:fs';
import {besselYJet,besselYCoefficients} from '../../js/special-functions/bessel-y.js';import {besselJJet} from '../../js/special-functions/bessel-j.js';
const nums=s=>s.split(',').map(Number);
const close=(a,b,t=3e-12)=>assert.ok(Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),`${a} != ${b}`);
test('Independent exact coefficients and Bessel Y/J jets',()=>{
 const path=new URL('.',import.meta.url);const files=readdirSync(path).filter(x=>/^bessel-y-fixtures-\d+\.txt$/.test(x));assert.ok(files.length>=3);
 for(const file of files)for(const line of readFileSync(new URL(file,path),'utf8').trim().split('\n')){
  const f=line.split('|'),n=+f[1];
  if(f[0]==='c'){const r=besselYCoefficients(n,12);assert.equal(r.orderSign,+f[2]);const singular=f[3]==='-'?[]:f[3].split(',').map(v=>{const [p,q]=v.split(':');return {power:+p,ratio:q.split('/')}});assert.deepEqual(r.singular,singular);assert.deepEqual(r.harmonicWeights,f[4].split(',').map(v=>v.split('/')));}
  else{const x=+f[2],r=besselYJet(n,x),z=[r.value,r.derivative,r.secondDerivative],w=nums(f[3]);z.forEach((v,j)=>{close(v,w[j]);assert.ok(Math.abs(v-w[j])<=r.absoluteRoundoffIndicators[j]+1e-300);if(r.relativeResolved[j]&&w[j]!==0){assert.equal(Math.sign(v),Math.sign(w[j]));assert.ok(r.relativeIndicators[j]!==null);}else assert.equal(r.relativeIndicators[j],null);});const jj=nums(f[4]);[r.jValue,r.jDerivative,r.jSecondDerivative].forEach((v,j)=>close(v,jj[j]));assert.ok(Math.abs(r.wronskianResidual)<4e-12);assert.ok(Math.abs(r.normalizedOdeResidual)<4e-12);}
 }
});
test('Singular exclusion, signed order and actual J reuse',()=>{
 for(const [n,x] of [[17,2],[-17,2],[1.5,1],[0,8.000000000000002],[1,0],[1,-1],[1,Number.MIN_VALUE],[0,NaN],[0,true],[0,2**-30-2**-83]])assert.throws(()=>besselYJet(n,x));
 for(const q of [0,13,1.5])assert.throws(()=>besselYCoefficients(2,q));
 for(let n=0;n<=16;n++)for(const x of [2**-30,.25,3,6,8]){const a=besselYJet(n,x),b=besselYJet(-n,x),p=besselJJet(n,x);assert.equal(a.jValue,p.value);assert.equal(a.jDerivative,p.derivative);assert.equal(a.jSecondDerivative,p.secondDerivative);assert.equal(a.singularTerms,n);assert.equal(a.regularTerms,97);const s=n%2?-1:1;assert.equal(b.value,s*a.value);assert.equal(b.derivative,s*a.derivative);assert.equal(b.secondDerivative,s*a.secondDerivative);close(a.scaledWronskian,2/Math.PI);}
 const r=besselYJet(0,0.8935769662791675);assert.equal(r.relativeResolved[0],false);assert.equal(r.relativeIndicators[0],null);
});
