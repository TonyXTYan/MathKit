import {performance} from 'node:perf_hooks';
import os from 'node:os';
import {mhSample,gibbsSample,mcmcDiagnostics} from '../js/probability/mcmc.js';
const n=16,w=Array.from({length:n},(_,i)=>i+1),q=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>1+(i*7+j*3)%11));
const joint=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>1+i*3+j*2));
const path=mhSample(w,q,0,15469,8192);
for(const [label,fn] of [['MH 16 states, 8192 transitions',()=>mhSample(w,q,0,15469,8192)],['Gibbs 4x4, 8192 transitions',()=>gibbsSample(joint,0,15469,8192)],['ACF, 8193 observations, 128 lags',()=>mcmcDiagnostics(path.states,0,128)]]){
 const expected=JSON.stringify(fn());let ms=[];
 for(let i=0;i<5;i++){const t=performance.now(),r=fn();ms.push(performance.now()-t);if(JSON.stringify(r)!==expected)throw Error('replay mismatch');}
 ms.sort((a,b)=>a-b);console.log(label,ms[2].toFixed(3),'ms (median of 5, one warmup; replay exact)');
}
console.log(process.version,os.release(),os.cpus()[0].model,os.availableParallelism(),'available workers; sequential CPU only');
