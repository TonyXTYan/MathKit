import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {matrixExpTaylor as exp,symmetricLanczos as lanczos} from '../../js/linear-algebra/lanczos-exponential.js'
const nums=s=>s.split(',').map(Number),mat=(v,n)=>Array.from({length:n},(_,i)=>v.slice(i*n,(i+1)*n)),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const near=(x,y,tol=1e-11)=>assert(Math.abs(x-y)<=tol*Math.max(1,Math.abs(x),Math.abs(y)),`${x} vs ${y}`)
test('exact Taylor and independent symmetric eigen references',()=>{
 for(const l of readFileSync(new URL('../fixtures/lanczos-exponential.tsv',import.meta.url),'utf8').trim().split('\n')){
  const v=l.split('|'),n=+v[1]
  if(v[0]==='E'){const r=exp(mat(nums(v[5]),n),+v[2],+v[3],+v[4]);assert.equal(r.argumentNormInfinity,v[6]);assert.equal(r.tailBound,v[7]);assert.equal(r.matrix.flat().join(','),v[8]);continue}
  const A=mat(nums(v[3]),n),g=lanczos(A,nums(v[4]),+v[2]),e=nums(v[6]),m=g.basisDimension,S=A.map(r=>r.map(x=>x/g.scale))
  assert.equal(g.scale,+v[5]);assert(m>=1&&m<=+v[2]);assert(g.basisOrthogonality<1e-11&&g.ritzOrthogonality<1e-11&&g.projectedAsymmetry<1e-11)
  for(let j=0;j<m;j++){
   const q=g.ritzVectors.map(r=>r[j]),theta=g.valuesScaled[j],res=Math.hypot(...S.map((r,i)=>dot(r,q)-theta*q[i]))
   near(res,g.residualNormsScaled[j]);assert(Math.min(...e.map(x=>Math.abs(theta-x)))<=g.spectralNeighborhoodScaled[j]+1e-11)
   for(let i=0;i<m;i++){const qi=g.basis.map(r=>r[i]),qj=g.basis.map(r=>r[j]);near(g.projected[i][j],dot(qi,S.map(r=>dot(r,qj))))}
  }
  if(m===n)e.forEach((x,j)=>near(g.valuesScaled[j],x))
 }
})
test('stored-product cancellation and guarded domain',()=>{
 const b=1+2*Number.EPSILON,r=lanczos([[1,b],[b,b*b]],[b,-1],2)
 assert.equal(r.stopReason,'near-breakdown');assert(r.residualNormsScaled[0]>0);assert(Math.abs(r.residualNormsScaled[0]/2.693852775507012e-17-1)<1e-12)
 const e=lanczos([[1,1e-100],[1e-100,1]],[1,0],2);assert.equal(e.residualNormsScaled[0],1e-100);assert.throws(()=>lanczos([[1,1e-100],[1e-100,1]],[1,1e-100],2),/tiny Krylov product/)
 assert.equal(lanczos([[2,0],[0,3]],[1,0],2).stopReason,'computed-zero-residual')
 for(const args of [[[[1]],1,1,3],[[[1]],1,3,3],[[[1]],0,2,13],[[[true]],0,2,1],[Array(1),0,2,1]])assert.throws(()=>exp(...args))
 for(const args of [[[[1,2],[3,1]],[1,0],2],[[[1]],[0],1],[[[1]],[1],2],[[[1,0],[0,1e-101]],[1,0],2],[[[1]],[true],1]])assert.throws(()=>lanczos(...args))
})
