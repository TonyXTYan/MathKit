import {performance} from 'node:perf_hooks';
import {csrGmres,csrStationary} from '../js/linear-algebra/csr-iterative.js';
const n=128,rowPtr=[0],columns=[],values=[];
for(let i=0;i<n;i++){if(i>0){columns.push(i-1);values.push(-1);}columns.push(i);values.push(4);if(i+1<n){columns.push(i+1);values.push(.5);}rowPtr.push(columns.length);}
const m={rows:n,cols:n,rowPtr,columns,values},b=Array(n).fill(1);
for(const [name,run] of [['gmres',()=>csrGmres(m,b,12,128,1e-9,'diagonal')],['jacobi',()=>csrStationary(m,b,'jacobi',128,1e-9)],['gauss-seidel',()=>csrStationary(m,b,'gauss-seidel',128,1e-9)]]){
 for(let i=0;i<3;i++)run();const ts=[];let r;
 for(let i=0;i<11;i++){const t=performance.now();r=run();ts.push(performance.now()-t);}
 ts.sort((a,b)=>a-b);
 console.log(JSON.stringify({name,n,nnz:values.length,status:r.status,iterations:r.iterations,matvecs:r.matvecs,residual:r.trace.at(-1).relativeResidual,medianMs:ts[5],samples:11}));
}
