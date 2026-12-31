import os from 'node:os';import {performance} from 'node:perf_hooks';import {gaussianProcessCondition,gaussianPosteriorDraw} from '../js/analysis/numerical-gp.js';
const train=Array.from({length:32},(_,i)=>[i*.25]),y=train.map(a=>Math.sin(a[0])),at=Array.from({length:24},(_,i)=>[(i+.5)*.31]),z=at.map((_,i)=>Math.cos(i));
for(const [label,fn] of [['RBF 16 train / 12 test',()=>gaussianProcessCondition(train.slice(0,16),y.slice(0,16),at.slice(0,12),'rbf',.8,1,.1)],['Matérn3/2 32 train / 24 test',()=>gaussianProcessCondition(train,y,at,'matern32',.8,1,.1)],['Matérn1/2 32 train / 24 posterior draw',()=>gaussianPosteriorDraw(train,y,at,'matern12',.8,1,.1,z)]]){
 const warm=fn();if(!warm.resolved)throw Error(warm.reason);const expected=JSON.stringify(warm),ms=[];for(let i=0;i<5;i++){const t=performance.now(),r=fn();ms.push(performance.now()-t);if(JSON.stringify(r)!==expected)throw Error('replay mismatch');}ms.sort((a,b)=>a-b);console.log(label,ms[2].toFixed(3),'ms after warmup median 5, exact replay');
}
console.log(process.version,os.release(),os.cpus()[0].model,os.availableParallelism(),'available workers; scalar CPU only');
