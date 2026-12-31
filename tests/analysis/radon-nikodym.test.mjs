import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {finiteRadonNikodym as decomp,finiteDensityChain as chain,shrinkingIntervalSpike as spike} from '../../js/analysis/radon-nikodym.js';
const ints=s=>s==='-'?[]:s.split(',').map(Number),q=s=>s.split('/'),ds=s=>s.split(',').map(v=>v==='-'?null:q(v)),csv=s=>s==='-'?[]:s.split(','),ix=s=>s==='-'?null:+s;
test('180 independent finite measure and spike fixtures',()=>{
 for(let k=1;k<=3;k++)for(const line of readFileSync(new URL(`../radon-nikodym-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
  const a=line.split('|');
  if(a[0]==='d'){const r=decomp(ints(a[1]),ints(a[2]),ints(a[3]));assert.deepEqual([r.muTotal,r.nuTotal,r.acMasses,r.singularMasses,r.acTotal,r.singularTotal,r.density,r.absoluteContinuityWitness,r.mutuallySingular,r.singularSupport,r.muNullAtoms,r.integral,r.acIntegral,r.singularIntegral,r.densityIntegral],
   [a[4],a[5],csv(a[6]),csv(a[7]),a[8],a[9],ds(a[10]),ix(a[11]),a[12]==='1',ints(a[13]),ints(a[14]),a[15],a[16],a[17],a[16]]);assert.equal(r.absolutelyContinuous,a[11]==='-');assert.ok(r.certificateValid);}
  else if(a[0]==='c'){const r=chain(ints(a[1]),ints(a[2]),ints(a[3]));assert.equal(r.nuNotDominatedByMu,ix(a[4]));assert.equal(r.rhoNotDominatedByNu,ix(a[5]));assert.equal(r.certificateValid,a[6]==='ok');if(a[6]==='ok'){assert.deepEqual([r.nuOverMu,r.rhoOverNu,r.rhoOverMu,r.product,r.zeroExtended],[ds(a[7]),ds(a[8]),ds(a[9]),ds(a[10]),ints(a[11])]);assert.equal(r.status,'verified');}else assert.equal(r.status,'hypotheses-fail');}
  else {const r=spike(...a.slice(1,7).map(Number));assert.deepEqual([r.point,r.epsilon,r.value,r.supportMeasure,r.strictSuperlevelMeasure,r.integral,r.l1Norm,r.l2NormSquared,r.pointwiseZeroFrom,r.dominatorIntegralLowerBound],[q(a[7]),q(a[8]),a[9],q(a[10]),q(a[11]),q(a[12]),q(a[12]),q(a[13]),a[14],q(a[15])]);assert.equal(r.dyadicIntervals.length,+a[6]);r.dyadicIntervals.forEach((v,j)=>assert.deepEqual(v,{order:String(2**j),left:['1',String(2**(j+1))],right:['1',String(2**j)],integralLowerBound:['1','2']}));assert.ok(r.certificateValid);}
 }
});
test('Domain and exact endpoint/null conventions',()=>{
 for(const a of [[[],[],[]],[[0],[1],[1,2]],[[0],[-1],[1]],[[1000001],[0],[0]],[[0],[0],[true]],[Array(1),[0],[0]]])assert.throws(()=>decomp(...a));
 assert.throws(()=>chain([0],[0],Array(1)));assert.throws(()=>spike(0,0,1,1,1,1));assert.throws(()=>spike(1,2,1,1,1,1));assert.throws(()=>spike(1,0,1,0,1,1));assert.throws(()=>spike(1,0,1,1,1,21));
 assert.deepEqual(decomp([0],[0],[1000000]).density,[null]);assert.deepEqual(chain([1],[0],[0]).zeroExtended,[0]);
 assert.equal(spike(3,1,3,3,1,20).value,'0');assert.deepEqual(spike(3,1,3,3,1,20).strictSuperlevelMeasure,['0','1']);
});
