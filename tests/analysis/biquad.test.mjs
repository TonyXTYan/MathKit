import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {biquad,biquadResponse,filterCascade,cascadeResponse,biquadMetrics,filteredLockIn} from '@tonyxtyan/mathkit/analysis';
const near=(x,y,t=1e-10)=>assert.ok(Math.abs(x-y)<=t*Math.max(1,Math.abs(y)),`${x} != ${y}`);
test('independent high-precision biquad responses',()=>{
 for(const row of readFileSync(new URL('../fixtures-biquad.txt',import.meta.url),'utf8').trim().split('\n')){
  const [k,f0,q,f,re,im,gd]=row.split(' '),r=biquadResponse(k,+f0,+q,+f);
  assert.ok(Math.hypot(r.re-re,r.im-im)<=1e-10*Math.max(1e-290,Math.hypot(+re,+im)),row);
  if(gd==='null'){assert.equal(r.phase,null);assert.equal(r.groupDelay,null);}else near(r.groupDelay,+gd,1e-9);
 }
});
test('impulse, cascade, calibration, guards',()=>{
 const spec=['lowpass',.025,.707];let m=biquadMetrics(...spec,2048);
 near(m.noiseGain,m.impulse.reduce((s,x)=>s+x*x,0));assert.ok(m.settled&&m.tailEnergy>=0);near(m.enbwUnitCycles,m.noiseGain/2);
 let y=filterCascade(Array(2048).fill(1),[spec,spec]);near(y.at(-1),1);
 const c=cascadeResponse([spec,spec],.1),r=biquadResponse(...spec,.1);near(c.re,r.re*r.re-r.im*r.im);near(c.groupDelay,2*r.groupDelay);
 const trace=Array.from({length:2048},(_,j)=>2*Math.cos(2*Math.PI*.125*j+.3));
 let lock=filteredLockIn(trace,.125,0,[spec,spec]);near(lock.coherent.x,2*Math.cos(.3));near(lock.coherent.y,2*Math.sin(.3));near(lock.filtered.at(-1).amplitude,2,1e-4);
 let det=filteredLockIn(Array.from({length:2048},(_,j)=>Math.cos(2*Math.PI*(.125+1/256)*j)),.125,0,[spec,spec]);let u=det.filtered[1536],v=det.filtered[1600];near(Math.cos(v.phase-u.phase),0,1e-3);
 const hp=biquadResponse('highpass',.1,.707,0);assert.equal(hp.magnitude,0);assert.equal(hp.phase,null);
 const n=biquadResponse('notch',.1,16,.1+2**-56);assert.ok(n.magnitude>0);
 for(const f of [()=>biquad('x',.1,1),()=>biquad('lowpass',.001,1),()=>biquad('lowpass',.1,Infinity),()=>filterCascade([1],[]),()=>biquadMetrics(...spec,2),()=>filteredLockIn([1],0,0,[spec]),()=>filteredLockIn([1],.125,0,[['notch',.1,1]])])assert.throws(f);
});
