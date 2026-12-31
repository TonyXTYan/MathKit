import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {fredholmTrapezoid as F,volterraTrapezoid as V} from '../../js/numerical-analysis/integral-equations.js';
const arr=s=>s.split(',').map(Number),mat=s=>s.split(';').map(arr),norm=a=>Math.max(0,...a.map(Math.abs));
function near(a,b,scale,tol=5e-10){assert.equal(a.length,b.length);assert.ok(norm(a.map((v,i)=>v-b[i]))<=tol*Math.max(scale,1e-300),`error ${norm(a.map((v,i)=>v-b[i]))} scale ${scale}`);}
test('74 independent exact assembly and high precision second-kind solves',()=>{
 let count=0;for(const f of readdirSync('tests/fixtures').filter(x=>x.startsWith('integral-equations-')).sort())for(const l of readFileSync('tests/fixtures/'+f,'utf8').trim().split('\n')){
 const q=l.split('|'),causal=q[0]==='V',T=Number(q[1]),lam=Number(q[2]),K=mat(q[3]),src=arr(q[4]),u=arr(q[5]),c=arr(q[6]),[cq,cond]=arr(q[7]),diag=arr(q[8]),z=(causal?V:F)(K,src,T,lam);count++;
 assert.equal(z.resolved,true,z.reason);near(z.values,u,norm(u));near(z.correction,c,norm(c));near([z.contractionQ],[cq],Math.abs(cq));near(z.matrix.map((r,i)=>r[i]),diag,norm(diag));assert.ok(z.conditionMetric>=cond*(1-1e-8));if(!causal&&z.weakIterations===0&&z.conditionMetricKind!=='exact-identity')near([z.conditionMetric],[cond],cond,1e-7);assert.ok(z.backwardResidual<=64*z.values.length*Number.EPSILON);assert.equal(z.contractiveErrorIndicator!==null,cq<1-64*z.values.length*Number.EPSILON);
 }assert.equal(count,74);
});
function manufactured(n,causal){let x=Array.from({length:n+1},(_,i)=>i/n),K=x.map((a,i)=>(causal?x.slice(0,i+1):x).map(b=>a+2*b+a*b)),f=x.map(v=>{const e=causal?v:1,A=e+e*e/2+e**3/3,B=e*e/2+e**3/3+e**4/4;return 1+v+v*v-.125*(v*A+(2+v)*B);});return[K,f,x.map(v=>1+v+v*v)];}
test('manufactured nonconvolution polynomial continuum refinement and causal reference',()=>{
 for(const causal of [false,true]){let prev=Infinity;for(const n of [4,8,16,32,64]){const [K,f,ex]=manufactured(n,causal),z=(causal?V:F)(K,f,1,.125);assert.equal(z.resolved,true);let er=norm(z.values.map((v,i)=>v-ex[i]));assert.ok(prev>3.5*er);prev=er;}assert.ok(prev<1e-4);}
 let prev=Infinity;for(const n of [4,8,16,32,64]){let K=Array.from({length:n+1},(_,i)=>Array(i+1).fill(1)),z=V(K,Array(n+1).fill(1),1,.5),er=Math.abs(z.values.at(-1)-Math.exp(.5));assert.ok(prev>3.5*er);prev=er;}assert.ok(prev<1e-5);
});
test('exact identity, weak coupling, exact stored boundary and refusals',()=>{
 const f=[1e99,1e-100,-1e99,0],K=Array.from({length:4},()=>Array(4).fill(1));
 for(const z of [F(K,f,1,0),V(K.map((r,i)=>r.slice(0,i+1)),f,1,0)]){assert.deepEqual(z.values,f);assert.equal(z.residualInfinity,0);}
 const tiny=F(Array.from({length:5},()=>Array(5).fill(1e-100)),Array(5).fill(1e100),1,1e-100);assert.equal(tiny.resolved,true);assert.equal(tiny.weakIterations,3);assert.equal(tiny.correctionVisible,false);near(tiny.correction,Array(5).fill(1e-100),1e-100,2e-15);assert.equal(tiny.residualInfinity,1e-100);
 const k=Array.from({length:3},()=>Array(3).fill(0));k[0][0]=2**-30;assert.equal(F(k,[1,1,1]).weakIterations,3);k[0][0]=2**-30+2**-82;const above=F(k,[1,1,1]);assert.equal(above.resolved,true);assert.equal(above.weakIterations,0);k[0][0]=2**-30;k[0][1]=1e-100;assert.equal(F(k,[1,1,1]).resolved,false);
 const singular=Array.from({length:5},()=>Array(5).fill(1));assert.equal(F(singular,Array(5).fill(1),1,1).resolved,false);const causal=Array.from({length:5},(_,i)=>Array(i+1).fill(0));causal[2][2]=8;assert.equal(V(causal,Array(5).fill(1)).resolved,false);
 assert.throws(()=>F(K,Array(4),1,1));assert.throws(()=>F(K,[1,1,1,1],1,1e-101));assert.throws(()=>V(K,[1,1,1,1]));
});
