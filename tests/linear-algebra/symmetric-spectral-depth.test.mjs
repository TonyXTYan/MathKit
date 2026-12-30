import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {realEigen2,symmetricEigen,spectralProjector,symmetricResolvent} from '../../js/linear-algebra/random-matrices.js';
const arr=s=>s===''?[]:s.split(',').map(Number), mat=(v,n)=>Array.from({length:n},(_,i)=>v.slice(i*n,(i+1)*n));
const close=(a,b,scale,tol=5e-12)=>{assert.equal(a.length,b.length);for(let i=0;i<a.length;i++)assert.ok(Math.abs(a[i]-b[i])<=tol*scale+Number.MIN_VALUE,`${a[i]} vs ${b[i]} scale ${scale}`);};
test('spectral depth independent exact/high precision fixtures',()=>{
 for(const f of readdirSync('tests/fixtures').filter(v=>v.startsWith('symmetric-spectral-depth-')))for(const l of readFileSync('tests/fixtures/'+f,'utf8').trimEnd().split('\n')){
  const x=l.split('|');if(x[0]==='E'){const A=mat(arr(x[1]),2),g=realEigen2(A),s=Math.max(...A.flat().map(Math.abs))||1;assert.equal(g.kind,x[2]);if(g.values)close(g.values.flat(),arr(x[3]),s);else assert.equal(x[2],'unresolved');continue;}
  const n=Number(x[1]),A=mat(arr(x[2]),n),s=Math.max(...A.flat().map(Math.abs))||1;
  if(x[0]==='S'){const g=symmetricEigen(A);close(g.values,arr(x[3]),s);assert.ok(Math.hypot(...g.residualsScaled)<5e-13);assert.ok(g.orthogonalityResidual<5e-13);}
  if(x[0]==='P'){const g=spectralProjector(A,...arr(x[3]));assert.equal(g.rank,Number(x[4]));close(g.projector.flat(),arr(x[5]),1);}
  if(x[0]==='R'){const g=symmetricResolvent(A,Number(x[3]));const v=arr(x[4]);close(g.matrix.flat(),v,Math.max(...v.map(Math.abs))||1);assert.ok(g.residual<1e-10);}
 }
});
test('spectral caps, ambiguity, exact tie, center cancellation and eigenspaces',()=>{
 const A=Array.from({length:32},(_,i)=>Array.from({length:32},(_,j)=>i===j?2:(i^1)===j?1:0)),e=symmetricEigen(A),p=spectralProjector(A,0,2),r=symmetricResolvent(A,0);
 assert.equal(e.values.length,32);close(e.values,[...Array(16).fill(1),...Array(16).fill(3)],1);assert.equal(p.rank,16);assert.equal(p.indices.length,16);assert.ok(r.residual<1e-10);
 for(const a of [[],[[1,2]],[[true]],[[Infinity]],[[1e101]],[[1e-201]],[[1,0],[0,1e-101]],[[1,2],[3,1]],Array.from({length:33},()=>Array(33).fill(0))])assert.throws(()=>symmetricEigen(a));
 assert.throws(()=>spectralProjector([[1]],1,2));assert.throws(()=>spectralProjector([[1]],2,0));assert.throws(()=>symmetricResolvent([[1]],1));
 assert.throws(()=>symmetricResolvent([[1]],Infinity));assert.equal(realEigen2([[2**53,1],[0,2**53+1]]).kind,'defective');
 const a=5e99,d=-4.999999999999999e99,g=realEigen2([[a,9e99],[-1e100,d]]);assert.equal(g.kind,'complex');assert.equal(g.values[0][0],a/2+d/2);
 assert.equal(realEigen2([[1e100,1e100],[-1e100,-1e100]]).kind,'unresolved');
 assert.equal(realEigen2([[1e100,1e100],[1e100,1e100]]).kind,'unresolved');
 const gapA=[[1,2e-15],[2e-15,1+1e-13]],mid=(gapA[0][0]+gapA[1][1])/2;
 assert.throws(()=>spectralProjector(gapA,.5,mid),/unresolved spectral subspace/);
 const cluster=spectralProjector([[1,2e-15,0],[2e-15,1+1e-13,0],[0,0,3]],.5,1.5);
 assert.equal(cluster.rank,2);close(cluster.projector.flat(),[1,0,0,0,1,0,0,0,0],1);assert.ok(cluster.sensitivity<1e-6);
 assert.deepEqual(spectralProjector(gapA,.5,1.5).projector,[[1,0],[0,1]]);
 assert.deepEqual(spectralProjector(gapA,-1,0).projector,[[0,0],[0,0]]);
});
