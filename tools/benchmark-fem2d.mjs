import {performance} from 'node:perf_hooks';
import {fem2dSolve} from '../js/numerical-analysis/fem2d.js';
for(const n of [4,6,10]){
 const f=Array.from({length:(n+1)**2},(_,i)=>Math.sin(Math.PI*(i%(n+1))/n)*Math.sin(Math.PI*Math.floor(i/(n+1))/n));
 const run=()=>fem2dSolve(n,n,1,1,[2,-.25,1],f,[0,0,0],2);
 const first=JSON.stringify(run().values);for(let i=0;i<3;i++)run();let t=[];
 for(let j=0;j<5;j++){let s=performance.now(),z=run();t.push(performance.now()-s);if(!z.resolved||JSON.stringify(z.values)!==first)throw Error('parity');}
 console.log({n,free:(n-1)**2,medianMs:t.sort((a,b)=>a-b)[2],replay:true});
}
