import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {fem2dSolve,fem2dAssemble} from '../../js/numerical-analysis/fem2d.js';
const arr=s=>s.split(',').map(Number),norm=a=>Math.max(...a.map(Math.abs)),near=(a,b,s)=>assert.ok(a.length===b.length&&norm(a.map((v,i)=>v-b[i]))<=5e-10*Math.max(s,1e-200),`error ${norm(a.map((v,i)=>v-b[i]))} scale ${s}`);
test('72 exact triangle and independent sparse FEM references',()=>{
 let count=0;
 for(const f of readdirSync('tests/fixtures').filter(x=>x.startsWith('fem2d-')).sort())for(const row of readFileSync('tests/fixtures/'+f,'utf8').trim().split('\n')){
  const [nx,ny,lx,ly,d]=row.split('|').slice(0,5).map(Number),[t,src,bc,b,u,w,r,diag,k0,b0,ener]=row.split('|').slice(5).map(arr);
  const z=fem2dSolve(nx,ny,lx,ly,t,src,bc,d);assert.equal(z.resolved,true,z.reason);count++;
  near(z.load,b,norm(b));near(z.values,u,norm(u));near(z.correction,w,norm(w));near(z.residual,r,Math.max(norm(r),norm(b),norm(u)));near(z.K.map((v,i)=>v[i]),diag,norm(diag));near(z.local[0].stiffness.flat(),k0,norm(k0));near(z.localLoad[0],b0,Math.max(norm(b0),norm(b)));near([z.energy,z.elasticEnergy,z.externalWork,z.variationEnergy,z.work],ener,norm(ener));assert.ok(z.normalizedResidual<=1e-7);assert.equal(z.energyGapPrediction,z.variationEnergy);
 }
 assert.equal(count,72);
});
test('constant patch, cancellation, orientation and refinement',()=>{
 const z=fem2dSolve(2,2,1,1,[1,0,1],[-8,8,-8,0,0,0,0,0,0],[1e100,0,0],0);assert.equal(z.energy,0);assert.equal(z.externalWork,0);assert.equal(z.energyGapPrediction,0);
 for(let d=0;d<3;d++){let last=Infinity;for(const n of [2,4,6,8,10]){let exact=Array.from({length:(n+1)**2},(_,k)=>Math.sin(Math.PI*(k%(n+1))/n)*Math.sin(Math.PI*Math.floor(k/(n+1))/n));let v=fem2dSolve(n,n,1,1,[1,0,1],exact.map(x=>2*Math.PI**2*x),[0,0,0],d);assert.equal(v.resolved,true);let er=norm(v.values.map((x,i)=>x-exact[i]));assert.ok(er<last);last=er;}assert.ok(last<.06);}
 let v=fem2dSolve(2,3,1,2,[1,0,1],Array(12).fill(0),[1e99,0,0]);assert.ok(v.values.every(x=>x===1e99));assert.equal(v.energy,0);
 const a=fem2dAssemble(2,3,1,2,[1,.5,2],Array(12).fill(1),2);assert.equal(a.triangles.length,12);for(const tri of a.triangles){let [p,q,r]=tri.map(i=>a.nodes[i]);assert.ok((q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])>0);}assert.throws(()=>fem2dAssemble(2,2,1,1,[1,1,1],Array(9).fill(1)));assert.throws(()=>fem2dAssemble(2,2,1,1,[1,0,1],Array(9)));assert.throws(()=>fem2dAssemble(11,2,1,1,[1,0,1],[]));assert.equal(fem2dSolve(2,2,1,1,[1,0,1],Array(9).fill(1),[1e100,0,0]).resolved,false);
});
