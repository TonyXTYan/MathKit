import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import * as P from '../../js/analysis/numerical-gp.js';
const rows=Array.from({length:9},(_,i)=>fs.readFileSync(new URL('../fixtures/numerical-gp-'+(i+1)+'.tsv',import.meta.url),'utf8').trim().split('\n').filter(l=>!l.startsWith('#')).map(l=>l.split('\t'))).flat();
const vec=s=>s.split(',').map(Number),mat=s=>s.split(';').map(vec);function near(x,y,scale=1,tol=3e-8){assert.ok(Number.isFinite(x)&&Math.abs(x/scale-y/scale)<=tol*Math.max(1,Math.abs(y/scale)),x+' vs '+y);}
function kNear(x,y){if(y===0)assert.equal(x,0);else assert.ok(Math.abs(x-y)<=Math.max(8*Number.MIN_VALUE,2e-11*Math.abs(y)),x+' vs '+y);}
function cmp(a,b,s,tol){assert.equal(a.length,b.length);a.forEach((x,i)=>near(x,b[i],s,tol));}
test('285 independent 100 digit kernels, GP means/covariance/likelihood/draw fixtures',()=>{assert.equal(rows.length,285);let accepted=0,refused=0;for(const[t,...a] of rows){const kind=a[0],l=+a[1],v=+a[2],s=Math.sqrt(v);
 if(t==='K'){const r=P.covarianceKernel(mat(a[3]),mat(a[4]),kind,l,v),q=mat(a[5]);r.forEach((row,i)=>row.forEach((x,j)=>kNear(x,q[i][j])));}
 else if(t==='C'||t==='G'){const r=P.gaussianProcessCondition(mat(a[4]),vec(a[5]),mat(a[6]),kind,l,v,+a[3]);if(t==='G'){assert.equal(r.resolved,false,JSON.stringify(a));refused++;continue;}assert.equal(r.resolved,true,JSON.stringify({r,a}));accepted++;const y=vec(a[5]),tol=Math.max(3e-8,2e-12*Math.max(...y.map(x=>Math.abs(x/s))));cmp(r.mean,vec(a[7]),s,tol);const z=mat(a[8]);r.latentCovariance.forEach((row,i)=>cmp(row,z[i],v,2e-10));for(let i=0;i<z.length;i++){const expected=z[i][i];if(expected>0)assert.ok(Math.abs(r.latentVariance[i]/expected-1)<=2e-5);else assert.equal(r.latentVariance[i],0);}cmp(r.observationVariance,vec(a[9]),v,2e-10);near(r.logMarginalLikelihood,+a[10],1,2e-7);assert.ok(r.minPivotRelative>0&&r.reconstructionResidual<=64*mat(a[4]).length*Number.EPSILON&&r.solveResidual<=64*mat(a[4]).length*Number.EPSILON&&r.conditionIndicator<=1e-3&&r.meanSensitivity<=1e-3&&r.likelihoodSensitivity<=1e-3&&r.varianceSensitivity<=1e-3);}
 else if(t==='P'){const r=P.gaussianPriorDraw(mat(a[3]),kind,l,v,vec(a[4]));assert.equal(r.resolved,true);cmp(r.draw,vec(a[5]),s,3e-8);}
 else if(t==='S'){const r=P.gaussianPosteriorDraw(mat(a[4]),vec(a[5]),mat(a[6]),kind,l,v,+a[3],vec(a[7]));assert.equal(r.resolved,true);cmp(r.draw,vec(a[8]),s,3e-8);}
 else assert.fail(t);
 }assert.ok(accepted>100&&refused>=15);});
test('conditioning, physical tails, singular sampling, input guards and scale separation',()=>{
 for(const y of [1,1e6]){const r=P.gaussianProcessCondition([[0],[0]],[y,-y],[[1]],'rbf',1,1,2**-40);assert.equal(r.resolved,false);}
 const moderate=P.gaussianProcessCondition([[0],[0]],[1e6,-1e6],[[1]],'rbf',1,1,1e-4);assert.equal(moderate.resolved,true);assert.ok(Math.abs(moderate.mean[0])<1e-5);
 for(const[k,d] of [['rbf',40],['matern12',800]]){kNear(P.covarianceKernel([[0]],[[d]],k,1,1e100)[0][0],3.667874584177687e-248);assert.equal(P.gaussianProcessCondition([[0]],[1],[[d]],k,1,1e100,1e99).resolved,false);}
 assert.equal(P.gaussianPriorDraw([[0],[0]],'rbf',1,1,[0,1]).resolved,false);assert.equal(P.gaussianPosteriorDraw([[0]],[1],[[0],[0]],'rbf',1,1,.1,[0,1]).resolved,false);
 let r=P.gaussianProcessCondition([[0]],[0],[[0]],'linear',1,1,1);assert.equal(r.resolved,true);assert.deepEqual(r.mean,[0]);assert.deepEqual(r.latentVariance,[0]);assert.deepEqual(r.observationVariance,[1]);
 assert.equal(P.gaussianPriorDraw([[0]],'linear',1,1,[0]).resolved,false);
 for(const[f,args] of [[P.covarianceKernel,[Array(1),[[0]],'rbf',1,1]],[P.covarianceKernel,[[[0]],[[0,1]],'rbf',1,1]],[P.covarianceKernel,[[[2**-201]],[[1]],'linear',1,1]],[P.gaussianProcessCondition,[[[0]],[1],[[0]],'rbf',1,1,0]],[P.gaussianProcessCondition,[[[0]],[1],[[0]],'rbf',1,1,2**-41]],[P.gaussianProcessCondition,[[[0]],[2**-201],[[0]],'rbf',1,1,1]],[P.gaussianProcessCondition,[[[true]],[1],[[0]],'rbf',1,1,1]],[P.gaussianPosteriorDraw,[[[0],[0]],[1,-1],[[1]],'rbf',1,1,2**-40,[]]],[P.gaussianPriorDraw,[[[0]],'rbf',1,1,[Infinity]]]])assert.throws(()=>f(...args),RangeError);
});
