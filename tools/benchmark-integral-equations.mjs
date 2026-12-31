import {performance} from 'node:perf_hooks';
import {fredholmTrapezoid,volterraTrapezoid} from '../js/numerical-analysis/integral-equations.js';
for(const causal of [false,true])for(const n of (causal?[16,64,256]:[16,32,64])){
 const x=Array.from({length:n+1},(_,i)=>i/n),K=x.map((v,i)=>(causal?x.slice(0,i+1):x).map(w=>v+2*w+v*w)),f=x.map(v=>1+v+v*v);
 const run=()=> (causal?volterraTrapezoid:fredholmTrapezoid)(K,f,1,.125),first=JSON.stringify(run().values);
 for(let i=0;i<3;i++)run();let ts=[];for(let i=0;i<5;i++){const start=performance.now(),z=run();ts.push(performance.now()-start);if(!z.resolved||JSON.stringify(z.values)!==first)throw new Error('parity');}
 console.log({causal,n,medianMs:ts.sort((a,b)=>a-b)[2],replay:true});
}
