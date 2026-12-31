import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {legendreCoefficients,legendreJet,associatedLegendre,sphericalHarmonic,gaussLegendre} from '../../js/special-functions/legendre-spherical.js';
const nums=s=>s.split(',').map(Number);
function close(a,b,t=2e-11){assert.ok(Math.abs(a-b)<=t*Math.max(1,Math.abs(b)),`${a} != ${b}`);}
function relative(a,b,t=2e-11){if(b===0)close(a,b,2e-13);else assert.ok(Math.abs(a-b)<=Math.max(2*Number.MIN_VALUE,t*Math.abs(b)),`${a} != ${b}`);}
function vec(a,b){assert.equal(a.length,b.length);a.forEach((x,i)=>close(x,b[i]));}
test('785 independent exact/high precision Legendre, spherical and Gauss fixtures',()=>{
 for(let k=1;k<=4;k++)for(const line of readFileSync(new URL(`./legendre-spherical-fixtures-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const f=line.split('|'),l=+f[1];
 if(f[0]==='c'){assert.deepEqual(legendreCoefficients(l),{numerators:f[2].split(','),denominator:f[3]});}
 else if(f[0]==='j'){const r=legendreJet(l,+f[2]);vec([r.value,r.derivative,r.secondDerivative],nums(f[3]));}
 else if(f[0]==='a'){const r=associatedLegendre(l,+f[2],+f[3]),a=nums(f[4]);relative(r.value,a[0]);relative(r.polarDerivative,a[1]);}
 else if(f[0]==='s'){
 const r=sphericalHarmonic(l,+f[2],+f[3],+f[4]);vec(r.value,nums(f[5]));vec(r.thetaDerivative,nums(f[6]));vec(r.phiDerivative,nums(f[7]));relative(r.amplitude,+f[8]);relative(r.normalization,+f[9]);
 if(f[10]==='null')assert.equal(r.absSquared,null);else relative(r.absSquared,+f[10],4e-11);
 if(f[11]==='null')assert.equal(r.logAbsSquared,null);else close(r.logAbsSquared,+f[11],1e-11);
 }else{const r=gaussLegendre(l);vec(r.nodes,nums(f[2]));vec(r.weights,nums(f[3]));assert.ok(r.certificateValid);assert.equal(r.theoreticalDegree,2*l-1);}
 }
});
test('ordinary and normalized spherical orthogonality in bounded Gauss rule',()=>{
 const {nodes,weights}=gaussLegendre(16);
 for(let l=0;l<=15;l++)for(let k=0;k<=15;k++){
 const v=nodes.reduce((s,x,j)=>s+weights[j]*legendreJet(l,x).value*legendreJet(k,x).value,0);
 close(v,l===k?2/(2*l+1):0,2e-13);
 }
 for(let l=0;l<=15;l++)for(let m=-l;m<=l;m++){
 const v=2*Math.PI*nodes.reduce((s,x,j)=>s+weights[j]*sphericalHarmonic(l,m,Math.acos(x),0).absSquared,0);close(v,1,2e-13);
 }
});
test('domain order, exact poles, cardinal phase, and small-power policy',()=>{
 for(const l of [-1,17,1.5,true,Infinity])assert.throws(()=>legendreJet(l,0));
 for(const x of [-1.0000000000000002,1.0000000000000002,NaN,true])assert.throws(()=>legendreJet(2,x));
 for(const m of [-3,3,1.5,true])assert.throws(()=>associatedLegendre(2,m,0));
 assert.throws(()=>sphericalHarmonic(2,1,2**-61,0));assert.throws(()=>sphericalHarmonic(2,1,Math.PI+1e-15,0));assert.throws(()=>gaussLegendre(0));
 for(const th of [0,Math.PI]){const r=sphericalHarmonic(2,1,th,Math.PI/2);assert.equal(r.amplitude===0,true);assert.equal(r.value[0]===0,true);assert.equal(r.absSquared,0);assert.equal(r.logAbsSquared,null);}
 const r=sphericalHarmonic(16,16,2**-59,0);assert.ok(r.amplitude!==0&&r.absSquared===null&&Number.isFinite(r.logAbsSquared));
 const g=sphericalHarmonic(3,-2,.7,Math.PI/2);assert.equal(g.value[1]===0,true);
});
