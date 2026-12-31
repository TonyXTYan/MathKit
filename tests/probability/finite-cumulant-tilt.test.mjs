import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {finiteCumulant,finiteTiltForMean} from '../../js/probability/finite-cumulant-tilt.js';
const rows=readFileSync(new URL('../fixtures/finite-cumulant-tilt.tsv',import.meta.url),'utf8').trim().split('\n'),vals=s=>s.split(',').map(Number);
function relative(x,y,line){if(y===0)assert.ok(x===0,line);else assert.ok(Math.abs(x-y)<=2e-10*Math.abs(y),line+' '+x+' vs '+y);}
test('independent 360-digit cumulants and inverse dual',()=>{
 for(const line of rows){const f=line.split('|'),xs=vals(f[1]),ws=vals(f[2]),theta=+f[3];
 if(f[0]==='m'){
  const v=finiteCumulant(xs,ws,theta),r=vals(f[5]);assert.deepEqual(v.baseMeanRational,vals(f[4]));
  for(const [x,y] of [[v.centeredCgf,r[0]],[v.meanShift,r[3]],[v.variance,r[4]],[v.rate,r[5]],[v.anchorOffset,r[6]]])relative(x,y,line);
  assert.ok(Math.abs(v.cgf-r[1])<=2e-12*(Math.abs(theta*v.baseMean)+r[0]+Number.MIN_VALUE),line);
  assert.ok(Math.abs(v.mean-r[2])<=2e-12*Math.max(1,Math.abs(r[2])),line);
  for(const [a,b] of [[v.probabilities,vals(f[6])],[v.logProbabilities,vals(f[7])]])for(let i=0;i<a.length;i++)relative(a[i],b[i],line);
 }else{
  const v=finiteTiltForMean(xs,ws,theta);assert.equal(v.status,'resolved',line);
  relative(v.theta,+f[4],line);relative(v.rate,+f[5],line);assert.ok(v.meanResidual<=v.meanTolerance);assert.ok(v.bracket[0]<=v.theta&&v.theta<=v.bracket[1]);
 }}
});
test('small tilt, dominant log-tail, exact endpoints and malformed domains',()=>{
 const v=finiteCumulant([0,10],[1,1],50);assert.equal(v.probabilities[1],1);relative(v.logProbabilities[1],-Math.exp(-500),'dominant log tail');
 assert.ok(finiteCumulant([-1,0,1],[1,2,1],1e-140).rate>0);
 assert.equal(finiteTiltForMean([0,1],[1,1],.5).status,'base-mean');
 assert.equal(finiteTiltForMean([0,1],[1,2],2/3).status,'unresolved-target');
 assert.equal(finiteTiltForMean([0,1],[1,2],1).status,'endpoint');
 assert.equal(finiteTiltForMean([0,1],[1,2],1-Number.EPSILON/2).status,'unresolved-target');
 assert.equal(finiteTiltForMean([0,1],[1,2],2).status,'outside-support');
 assert.equal(finiteTiltForMean([5,5],[1,1],5).status,'base-mean');
 assert.equal(finiteTiltForMean([-1000,999,1000],[1,1,1],999.9).status,'tilt-limit');
 for(const f of [()=>finiteCumulant([],[],0),()=>finiteCumulant([1],[0],0),()=>finiteCumulant(Array(1),[1],0),()=>finiteCumulant([0,1],[1,1],1e-141),()=>finiteCumulant([0,1000],[1,1],1),()=>finiteCumulant([0],[1.1],0),()=>finiteCumulant([1001],[1],0),()=>finiteTiltForMean([0],[1],NaN)])assert.throws(f);
});
