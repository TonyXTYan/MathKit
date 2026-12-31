import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import * as P from '../../js/numerical-analysis/chebyshev-green.js';
const rows=Array.from({length:16},(_,i)=>fs.readFileSync(new URL('../fixtures/chebyshev-green-'+(i+1)+'.tsv',import.meta.url),'utf8').trim().split('\n').filter(l=>!l.startsWith('#')).map(l=>l.split('\t'))).flat();
const vec=s=>s.split(',').map(Number),mat=s=>s.split(';').map(vec),norm=v=>Math.max(...v.map(Math.abs))||1;
function near(a,b,s=1,t=2e-10){assert.ok(Number.isFinite(a)&&Math.abs(a/s-b/s)<=t*Math.max(1,Math.abs(b/s)),a+' vs '+b);}
function relative(a,b){if(b===0)assert.equal(a,0);else assert.ok(Math.abs(a-b)<=Math.max(8*Number.MIN_VALUE,2e-11*Math.abs(b)),a+' vs '+b);}
function cmp(a,b,s,t){assert.equal(a.length,b.length);a.forEach((x,i)=>near(x,b[i],s,t));}
test('282 independent hundred-digit Chebyshev, BVP and Green references',()=>{assert.equal(rows.length,282);for(const [t,...a] of rows){
 if(t==='M'){const g=P.chebyshevLobatto(+a[0]);cmp(g.nodes,vec(a[1]),1,2e-15);for(const [m,s] of [[g.D,a[2]],[g.D2,a[3]]]){const q=mat(s);m.forEach((r,i)=>cmp(r,q[i],1,2e-11));}}
 else if(t==='D'){const r=P.chebyshevDifferentiate(vec(a[2]),+a[1]),q=vec(a[3]);cmp(r.derivative,q,norm(q),2e-9);}
 else if(t==='B'){const N=+a[0],k=+a[1],left=+a[2],right=+a[3],r=P.chebyshevDirichletBvp(vec(a[4]),left,right,k),q=vec(a[5]);assert.equal(r.resolved,true,JSON.stringify({r,a}));cmp(r.values,q,norm(q),2e-9);assert.equal(r.values[0],left);assert.equal(r.values[N],right);assert.ok(r.conditionEstimate>=1-1e-12&&r.conditionIndicator<=1e-3&&r.backwardResidual<=64*(N+1)*Number.EPSILON&&r.equationResidual<=1e-7&&r.correctionVisibility<=1e-6&&r.boundaryLiftVisibility<=1e-6&&r.parentBackwardError<=64*(N-1)*Number.EPSILON);assert.equal(r.boundaryLayerNodes,k===0?null:r.nodes.slice(1,-1).filter(x=>1+x<=1/k).length);assert.equal(r.boundaryLayerWarning,k>1&&r.boundaryLayerNodes<4);}
 else if(t==='G')relative(P.dirichletGreen(+a[0],+a[1],+a[2]),+a[3]);
 else if(t==='J'){const r=P.greenDerivativeJump(+a[0],+a[1]),q=vec(a[2]);relative(r.leftDerivative,q[0]);relative(r.rightDerivative,q[1]);near(r.jump,-1,1,2e-15);}
 else if(t==='L')relative(P.dirichletHomogeneousLift(+a[0],+a[1],+a[2],+a[3]),+a[4]);
 else assert.fail(t);
}});
test('coarse nodal residual is not continuum accuracy, loss guards and stable offsets',()=>{
 const r=P.chebyshevDirichletBvp([0,0,0],1,1,64);assert.equal(r.resolved,true);assert.ok(r.boundaryLayerWarning&&r.equationResidual<1e-12);relative(P.dirichletHomogeneousLift(0,1,1,64),3.207621781097276e-28);assert.ok(r.values[1]>1e-4);
 const a=P.chebyshevDirichletBvp(Array(65).fill(0),1,1,64);assert.equal(a.resolved,true);assert.ok(Math.abs(a.values[32]-P.dirichletHomogeneousLift(0,1,1,64))<1e-10);
 const d=P.chebyshevDifferentiate([1e16,1e16+2,1e16+4],1);cmp(d.derivative,[2,2,2],1,1e-14);cmp(P.chebyshevDifferentiate([1e16,1e16+2,1e16+4],2).derivative,[0,0,0],1,1e-14);
 relative(P.dirichletHomogeneousLift(1e-20,-1e100,1e100,1),8.509181282393215e79);relative(P.dirichletHomogeneousLift(1e-300,-1e100,1e100,2**-200),1e-200);relative(P.dirichletHomogeneousLift(-1+Number.EPSILON,0,1,64),7.31065873834045e-70);
 assert.throws(()=>P.dirichletHomogeneousLift(.8071355071014369,1e100,-1.3538931752919413e55,64),RangeError);
 assert.equal(P.chebyshevDirichletBvp([0,1,0],1e100,1e100,0).resolved,false);assert.equal(P.chebyshevDirichletBvp(Array(5).fill(0),1e16,1e16+2,0).resolved,false);
 let s=P.chebyshevDirichletBvp([0,0,0],-1e100,1e100,0);assert.equal(s.resolved,true);assert.deepEqual(s.values,[-1e100,0,1e100]);
 for(const [fn,args] of [[P.chebyshevLobatto,[1]],[P.chebyshevLobatto,[65]],[P.chebyshevDifferentiate,[[1,2,3],3]],[P.chebyshevDifferentiate,[Array(3),1]],[P.chebyshevDirichletBvp,[[0,0,0],0,0,65]],[P.chebyshevDirichletBvp,[[0,1e-101,0],0,0,0]],[P.dirichletGreen,[1.0001,0,1]],[P.dirichletGreen,[0,0,2**-201]],[P.greenDerivativeJump,[1,1]],[P.dirichletHomogeneousLift,[0,Infinity,0,1]]])assert.throws(()=>fn(...args),RangeError);
});
