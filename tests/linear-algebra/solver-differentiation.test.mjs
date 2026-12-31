import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {differentiateLinearSolve as d} from '../../js/linear-algebra/solver-differentiation.js';
const nums=s=>s.split(',').map(Number);
function check(a,b,ind){assert.equal(a.length,b.length);a.forEach((x,i)=>{assert.ok(Math.abs(x-b[i])<=Math.max(2e-12*Math.abs(b[i]),ind[i]),`${x} != ${b[i]}, indicator ${ind[i]}`);});}
test('Independent exact stored-input solver derivative fixtures',()=>{
 for(let k=1;k<=3;k++)for(const line of readFileSync(new URL(`../solver-differentiation-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const a=line.split('|'),n=+a[0],M=s=>{const v=nums(s);return Array.from({length:n},(_,i)=>v.slice(i*n,(i+1)*n))};
 const r=d(M(a[1]),nums(a[2]),nums(a[3]),M(a[4]),nums(a[5]));
 for(const [i,p] of [[6,r.primal],[7,r.adjoint],[8,r.tangent],[9,r.adjointTangent]])check(p.x,nums(a[i]),Array(n).fill(p.error));
 check(r.gradientA.flat(),nums(a[10]),r.gradientAAbsoluteIndicators.flat());check(r.hessianVectorA.flat(),nums(a[11]),r.hessianVectorAAbsoluteIndicators.flat());
 check([r.objective.value,r.directionalObjective.value],[+a[12],+a[13]],[r.objective.absoluteIndicator,r.directionalObjective.absoluteIndicator]);assert.ok(Math.abs(r.dualResidual)<=r.dualAbsoluteIndicator+1e-300);assert.equal(r.gradientB,r.adjoint.x);assert.equal(r.hessianVectorB,r.adjointTangent.x);
 }
});
test('Domain, conditioning, exact cancellation and zero direction',()=>{
 for(const a of [[[[1,2]],[1],[1],[[1]],[1]],[[[0]],[1],[1],[[1]],[1]],[[[1,0],[0,1e-8]],[1,1],[1,1],[[0,0],[0,0]],[0,0]],[[[2]],[2],[1],[[1]],[1]],[[[1]],[true],[1],[[1]],[1]],[[Array(1)],[1],[1],[[1]],[1]],[[[1e-51]],[1],[1],[[1]],[1]]])assert.throws(()=>d(...a));
 const r=d([[1,0],[0,1]],[0,0],[0,0],[[0,0],[0,0]],[0,0]);assert.ok(r.tangent.x.every(v=>v===0));assert.ok(r.hessianVectorA.flat().every(v=>v===0));
 const s=d([[2]],[3],[4],[[0]],[1]);assert.equal(s.tangent.x[0],.5);assert.equal(s.adjointTangent.x[0],0);assert.ok(Math.abs(s.hessianVectorA[0][0]+1)<1e-14);
});
