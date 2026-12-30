import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {smallSvd,truncatedSvd,principalComponents,leastSquaresFit,leastSquaresStep} from '@tonyxtyan/mathkit/linear-algebra';
const norm=a=>Math.hypot(...a.flat()),dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const col=(a,j)=>a.map(r=>r[j]),mag=a=>Math.max(1e-300,...a.flat().map(Math.abs));
const near=(a,b,scale,tol=5e-9)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=tol*Math.max(1e-300,Math.abs(b),scale),`${a} != ${b} (scale ${scale})`);
const matching=(a,b,scale)=>{assert.equal(a.length,b.length);a.forEach((v,i)=>near(v,b[i],scale));};
function orth(a,n){for(let i=0;i<n;i++)for(let j=0;j<n;j++)near(dot(col(a,i),col(a,j)),i===j?1:0,1,1e-10);}
function svdCheck(a,s,want){
  const scale=mag(want),n=a[0].length;
  matching(s.singularValues,want,scale);orth(s.left,s.rank);orth(s.right,n);
  assert.ok(s.sweeps<64);near(s.orthogonalityError,0,1,1e-10);
  for(let k=0;k<s.rank;k++)for(let i=0;i<a.length;i++)
    near(dot(a[i],col(s.right,k)),s.left[i][k]*s.singularValues[k],scale,1e-10);
  const residual=norm(a.map((r,i)=>r.map((x,j)=>x-s.left[i].reduce((t,v,k)=>t+v*s.singularValues[k]*s.right[j][k],0))));
  near(s.residualNorm,residual,scale,1e-10);
  near(residual,norm(want.slice(s.rank)),scale,1e-10);
}
function run(k,a,e){
  const m=a[0],n=a[1],extra=k==='truncate'||k==='pca'?2:1;
  const start=2+extra,x=Array.from({length:m},(_,i)=>a.slice(start+i*n,start+(i+1)*n)),rest=a.slice(start+m*n);
  const scale=norm(x);
  let j=0;const take=n=>{const r=e.slice(j,j+n);j+=n;return r;};const scalar=()=>take(1)[0];
  if(k==='svd'){
    const s=smallSvd(x,a[2]);assert.equal(s.rank,scalar());svdCheck(x,s,take(n));near(s.rankThreshold,a[2]*s.singularValues[0],mag(s.singularValues));if(s.rank===0)assert.equal(s.conditionEstimate,null);else near(s.conditionEstimate,s.singularValues[0]/s.singularValues[s.rank-1],1);return;
  }
  if(k==='truncate'){
    const r=truncatedSvd(x,a[2],a[3]);assert.equal(r.rank,scalar());assert.equal(r.componentsUsed,scalar());
    matching(r.singularValues,take(n),scale);near(r.residualNorm,scalar(),scale);near(r.tailEnergy,scalar(),scale*scale);
    near(norm(x.map((v,i)=>v.map((w,j)=>w-r.matrix[i][j]))),r.residualNorm,scale);return;
  }
  if(k==='pca'){
    const r=principalComponents(x,a[2],a[3]);assert.equal(r.rank,scalar());assert.equal(r.componentsUsed,scalar());
    const mean=take(n),cov=take(n*n),varn=take(n),ratio=take(n),res=scalar();
    matching(r.mean,mean,mag(mean));matching(r.covariance.flat(),cov,mag(cov));
    matching(r.explainedVariance,varn,mag(varn));matching(r.explainedVarianceRatio,ratio,1);
    near(r.residualNorm,res,Math.sqrt(m*Math.max(0,...varn)));assert.equal(r.zeroVariance,!!scalar());
    orth(r.components,n);near(r.orthogonalityError,0,1,1e-10);
    for(let j=0;j<n;j++)for(let i=0;i<n;i++)
      near(dot(r.covariance[i],col(r.components,j)),r.explainedVariance[j]*r.components[i][j],mag(cov),1e-9);
    near(r.explainedVariance.reduce((a,b)=>a+b,0),r.covariance.reduce((s,row,i)=>s+row[i],0),mag(varn));
    for(let i=0;i<m;i++)for(let j=0;j<n;j++)
      near(r.reconstructed[i][j],r.mean[j]+r.scores[i].reduce((v,t,k)=>v+t*r.components[j][k],0),mag(mean));
    return;
  }
  if(k==='fit'){
    const r=leastSquaresFit(x,rest,a[2]);assert.equal(r.rank,scalar());
    const c=take(n),f=take(m),res=take(m),rn=scalar();
    matching(r.coefficients,c,mag(c));matching(r.fitted,f,mag(rest));matching(r.residual,res,mag(rest));near(r.residualNorm,rn,norm(rest));
    const s=smallSvd(x,a[2]);
    for(let j=s.rank;j<n;j++)near(dot(r.coefficients,col(s.right,j)),0,mag(c),1e-10);
    near(norm(r.normalResidual),0,scale*norm(rest),1e-9);return;
  }
  if(k==='step'){
    const r=leastSquaresStep(x,rest.slice(0,m),rest.slice(m),a[2]);
    matching(r.gradient,take(n),Math.max(1,mag(r.gradient)));matching(r.next,take(n),Math.max(1,mag(r.next)));
    near(r.loss,scalar(),1);near(r.nextLoss,scalar(),1);const safe=scalar();
    if(safe===-1)assert.equal(r.safeMaxRate,null);else near(r.safeMaxRate,safe,safe);
    assert.equal(r.safeStep,!!scalar());if(r.safeStep)assert.ok(r.nextLoss<=r.loss+1e-12);return;
  }
  throw Error(k);
}
test('independent SVD, PCA, fit and gradient numerical fixtures',()=>{
  for(const line of readFileSync(new URL('./svd-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
    const [k,a,e]=line.split('|');run(k,a.split(',').map(Number),e.split(',').map(Number));
  }
});
test('tiny retained mode, repeated basis, low-rank minimum norm and gradient descent',()=>{
  const s=smallSvd([[1,0],[0,1e-10]]);assert.equal(s.rank,2);near(s.singularValues[1],1e-10,1e-10,1e-12);
  assert.equal(smallSvd([[1,0],[0,1e-13]]).rank,1);
  const rank1=leastSquaresFit([[1,2],[2,4],[3,6]],[1,2,3]);
  matching(rank1.coefficients,[.2,.4],1);near(dot(rank1.coefficients,[2,-1]),0,1);
  const a=[[1,1],[1,2],[1,3]],b=[3,5,7];let w=[0,0],previous=Infinity;
  for(let i=0;i<1000;i++){const r=leastSquaresStep(a,b,w,.15);assert.ok(r.nextLoss<=r.loss+1e-12);assert.ok(r.loss<=previous+1e-12);previous=r.loss;w=r.next;}
  matching(w,[1,2],1);
  assert.ok(leastSquaresStep(a,b,[0,0],1).nextLoss>leastSquaresStep(a,b,[0,0],1).loss);
});
test('domain guards and stable centering',()=>{
  for(const bad of [()=>smallSvd([]),()=>smallSvd([[1,2]]),()=>smallSvd([[1],[2,3]]),()=>smallSvd([Array(1)]),
    ()=>smallSvd([[NaN]]),()=>smallSvd([[1e101]]),()=>smallSvd([[1e-101]]),()=>smallSvd([[1]],1e-13),
    ()=>truncatedSvd([[1]],2),()=>principalComponents([[1]],1),()=>leastSquaresFit([[1]],[]),
    ()=>leastSquaresStep([[1]],[1],[0],-1),()=>leastSquaresStep([[1e-101]],[0],[0],0),
    ()=>leastSquaresStep([[1e100]],[1],[1e100],1)])assert.throws(bad,RangeError);
  const p=principalComponents([[1e16,0],[1e16+2,2],[1e16+4,4]],1);
  matching(p.covariance.flat(),[4,4,4,4],4);assert.equal(p.rank,1);
  const zero=principalComponents([[2,3],[2,3]],1);assert.equal(zero.rank,0);assert.equal(zero.zeroVariance,true);
});

test('cancellation-sensitive regression, moments and original-scale reconstruction',()=>{
  const a=[[1],[1],[1]],z=1e100;
  for(const b of [[z,1,-z],[z,-z,1],[1,z,-z],[1,-z,z],[-z,z,1],[-z,1,z]]){
    const exact=1/3,f=leastSquaresFit(a,b),g=leastSquaresStep(a,b,[0],.5);
    near(f.coefficients[0],exact,exact,1e-14);near(f.normalResidual[0],0,1,1e-14);
    near(g.gradient[0],-exact,exact,1e-14);near(g.next[0],1/6,1/6,1e-14);
    const p=principalComponents(b.map(v=>[v]),1);
    near(p.mean[0],exact,exact,1e-14);near(p.scores[b.indexOf(1)][0],2/3,2/3,1e-14);
    assert.deepEqual(p.reconstructed,b.map(v=>[v]));assert.equal(p.residualNorm,0);
  }
  const g=leastSquaresStep(a,[z,0,-z],[1],.5);assert.equal(g.gradient[0],1);assert.equal(g.next[0],.5);
  const d=2**-27,h=leastSquaresStep([[1+d],[1]],[1-d,-1],[0],.5);
  near(h.gradient[0],2**-55,2**-55,1e-14);near(h.next[0],-(2**-56),2**-56,1e-14);
  const p=principalComponents([[z,0],[1,1],[-z,0]],2);
  near(p.covariance[0][1],1/3,1/3,1e-14);near(p.covariance[1][0],1/3,1/3,1e-14);
  assert.equal(p.reconstructed[1][0],1);
  assert.deepEqual(principalComponents([[1e16],[1e16+2]],1).reconstructed,[[1e16],[1e16+2]]);
  near(smallSvd([[z,0],[0,1e-300]]).residualNorm,1e-300,1e-300,1e-14);
  assert.throws(()=>leastSquaresStep([[1]],[1e-300],[0],1),/Under-resolved/);
});
