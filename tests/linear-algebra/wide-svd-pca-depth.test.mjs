import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readdirSync,readFileSync} from 'node:fs';
import {economySvd,truncatedEconomySvd,economyPca} from '../../js/linear-algebra/svd.js';
const arr=s=>s===''?[]:s.split(',').map(Number);
const mat=(a,m,n)=>Array.from({length:m},(_,i)=>a.slice(i*n,(i+1)*n));
const scale=a=>Math.max(...a.flat().map(Math.abs))||1;
const close=(a,b,s,tol=5e-11)=>{assert.equal(a.length,b.length);a.forEach((v,i)=>assert.ok(Math.abs(v-b[i])<=tol*s+Number.MIN_VALUE,`${v} vs ${b[i]}`));};
function orth(Q,p){for(let i=0;i<p;i++)for(let j=0;j<p;j++)assert.ok(Math.abs(Q.reduce((s,r)=>s+r[i]*r[j],0)-+(i===j))<1e-10);}
test('wide economy SVD and PCA independent fixtures',()=>{
 for(const f of readdirSync('tests/fixtures').filter(v=>v.startsWith('wide-svd-pca-depth-')))for(const l of readFileSync('tests/fixtures/'+f,'utf8').trimEnd().split('\n')){
  const x=l.split('|'),m=Number(x[1]),n=Number(x[2]),A=mat(arr(x[3]),m,n),p=Math.min(m,n),s=scale(A);
  if(x[0]==='S'){
   const rt=Number(x[4]),k=Number(x[5]),g=economySvd(A,rt),t=truncatedEconomySvd(A,k,rt);
   assert.equal(g.left.length,m);assert.equal(g.right.length,n);assert.ok(g.left.every(r=>r.length===p)&&g.right.every(r=>r.length===p));orth(g.left,p);orth(g.right,p);
   close(g.singularValues,arr(x[8]),s);assert.equal(g.rankAmbiguous,Boolean(Number(x[7])));if(!g.rankAmbiguous)assert.equal(g.rank,Number(x[6]));
   assert.ok(g.effectiveSingularValues.slice(g.rank).every(v=>v===0));assert.equal(t.componentsUsed,Math.min(k,g.rank));
   const residual=Math.hypot(...A.flatMap((r,i)=>r.map((v,j)=>v/s-t.matrix[i][j]/s)));
   close([residual,t.residualNorm/s],[Number(x[9]),Number(x[9])],1);assert.ok(t.energyDiscrepancy<1e-10);
  }else{
   const g=economyPca(A,Number(x[5]),Boolean(Number(x[4]))),std=arr(x[8]),variance=arr(x[10]),cov=arr(x[11]),S=Number(x[13]);
   assert.equal(g.rank,Number(x[6]));close(g.mean,arr(x[7]),s);close(g.standardDeviation,std,Math.max(...std.map(Math.abs))||1);
   assert.deepEqual(g.constantColumns,arr(x[9]).map(Boolean));close(g.explainedVariance,variance,Math.max(...variance.map(Math.abs))||1);close(g.covariance.flat(),cov,Math.max(...cov.map(Math.abs))||1);
   assert.equal(g.components.length,n);assert.ok(g.components.every(r=>r.length===p));orth(g.components,p);close([g.residualNorm/S],[Number(x[12])],1);assert.ok(g.energyDiscrepancy<1e-10);
   assert.ok(g.scores.every(r=>r.length===g.componentsUsed));assert.equal(g.reconstructed.length,m);assert.ok(g.reconstructed.every(r=>r.length===n));
  }
 }
});
test('economy cap, rank truncation, repeated basis, standardization and bounds',()=>{
 const A=Array.from({length:16},(_,i)=>Array.from({length:128},(_,j)=>j===i?16-i:j===i+16?16-i:0)),g=economySvd(A),t=truncatedEconomySvd(A,3);
 assert.equal(g.rank,16);assert.equal(g.transposed,true);orth(g.left,16);orth(g.right,16);close(g.singularValues,Array.from({length:16},(_,i)=>Math.SQRT2*(16-i)),32);assert.ok(t.energyDiscrepancy<1e-10);
 const h=economySvd(A[0].map((_,j)=>A.map(r=>r[j])));assert.equal(h.transposed,false);close(h.singularValues,g.singularValues,32);
 const z=economySvd([[0,0,0],[0,0,0]]);assert.equal(z.rank,0);orth(z.left,2);orth(z.right,2);
 assert.equal(economySvd([[1,0,0],[0,1e-12,0]]).rankAmbiguous,true);
 const x=economyPca([[1,2,8,0],[2,6,8,1],[3,10,8,2]],1,true);assert.deepEqual(x.constantColumns,[false,false,true,false]);close(x.covariance.map((r,i)=>r[i]),[1,1,0,1],1);close(x.standardDeviation,[1,4,0,1],4);
 const y=economyPca([[1e-160,2e-160,4e-160],[2e-160,3e-160,4e-160],[3e-160,4e-160,4e-160]],1,true);close(y.covariance.map((r,i)=>r[i]),[1,1,0],1);
 for(const a of [[],[[1],[1,2]],[[Infinity]],[[true]],[[1e101]],[[1e-201]],[[1,1e-101]],Array.from({length:17},()=>Array(17).fill(0)),[Array(129).fill(0)]])assert.throws(()=>economySvd(a));
 for(const f of [()=>economySvd([[1]],1e-13),()=>truncatedEconomySvd([[1,2]],2),()=>economyPca([[1,2]],0),()=>economyPca([[1],[2]],1,1),()=>economyPca([[1e-160],[2e-160]],1,false)])assert.throws(f);
 const repeated=[[2,0,0],[0,2,0]];
 assert.equal(economySvd(repeated).basisAmbiguous,true);assert.equal(truncatedEconomySvd(repeated,1).selectionAmbiguous,true);
 const image=Array.from({length:16},(_,i)=>Array.from({length:64},(_,j)=>1+i*j+i*i*(j%7)));
 const low=truncatedEconomySvd(image,1),full=truncatedEconomySvd(image,3);
 assert.equal(full.rank,3);assert.ok(full.relativeResidual<1e-10);assert.ok(low.relativeResidual>full.relativeResidual+1e-4);
});
