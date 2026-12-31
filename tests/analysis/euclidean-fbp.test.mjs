import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {diskParallelSinogram,rampFilteredProjection,parallelFilteredBackprojection} from '../../js/analysis/euclidean-fbp.js';
const rows=readFileSync(new URL('../fixtures/euclidean-fbp.tsv',import.meta.url),'utf8').trim().split('\n'),vals=s=>s.split(',').map(Number);
const matrix=(a,n)=>Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));
function compare(a,b,label,indicator=Infinity){assert.equal(a.length,b.length,label);const scale=Math.max(...b.map(Math.abs));for(let i=0;i<a.length;i++){assert.ok(Math.abs(a[i]-b[i])<=2e-12*scale,label+' '+i);assert.ok(Math.abs(a[i]-b[i])<=indicator,label+' indicator '+i);}}
test('analytic disk, independent NumPy and DFT fixtures',()=>{
 for(const l of rows){const f=l.split('|');
 if(f[0]==='d'){const v=diskParallelSinogram(f[5].split(';').map(vals),+f[1],+f[2],+f[3],+f[4]);compare(v.projections.flat(),vals(f[6]),'disk');}
 else if(f[0]==='f'){const v=rampFilteredProjection(vals(f[1]),+f[2],f[3],+f[4]);compare(v.filtered,vals(f[5]),'filter',v.roundoffIndicator);compare(v.frequencyWeights,vals(f[6]),'weights');assert.ok(v.maxImaginary<=v.roundoffIndicator);}
 else{const v=parallelFilteredBackprojection(matrix(vals(f[9]),+f[1]),+f[3],+f[4],+f[5],+f[6],f[7],+f[8]);compare(v.filteredProjections.flat(),vals(f[10]),'filtered rows');compare(v.image.flat(),vals(f[11]),'fbp',v.roundoffIndicator);assert.deepEqual(v.relativeResolved,v.image.map(r=>r.map(x=>Math.abs(x)>1024*v.roundoffIndicator)));assert.equal(v.fullAngle,+f[6]===Math.PI);}
 }
});
test('zero/tangent, cancellation, shape and FOV guards',()=>{
 const tangent=diskParallelSinogram([[0,0,.125,1]],8,3,1);assert.ok(tangent.projections.flat().every(v=>v===0));assert.equal(tangent.nearTangentCount,6);
 const q=diskParallelSinogram([[0,0,.4,1e50],[0,0,.4,-1e50],[0,0,.4,1e-50]],16,4,1),small=diskParallelSinogram([[0,0,.4,1e-50]],16,4,1);assert.deepEqual(q.projections,small.projections);
 const z=parallelFilteredBackprojection(Array.from({length:3},()=>Array(8).fill(0)),1,8,.4);assert.ok(z.image.flat().every(v=>v===0));assert.equal(z.roundoffIndicator,0);
 const hann=rampFilteredProjection([1,0,0,0,0,0,0,0],1,'hann',2);assert.equal(hann.frequencyWeights[0],0);assert.equal(hann.frequencyWeights[8],0);
 for(const f of [()=>diskParallelSinogram([[.8,0,.2,1]],8,3,1),()=>diskParallelSinogram([[0,0,.1,1e-51]],8,3,1),()=>diskParallelSinogram([],7,3,1),()=>rampFilteredProjection(Array(8),1),()=>rampFilteredProjection([1e-101,0,0,0,0,0,0,0],1),()=>rampFilteredProjection(Array(8).fill(1),1,'bad'),()=>parallelFilteredBackprojection([Array(8).fill(0),Array(16).fill(0)],1,8,.4),()=>parallelFilteredBackprojection([Array(8).fill(0),Array(8).fill(0)],1,128,1)])assert.throws(f);
});
