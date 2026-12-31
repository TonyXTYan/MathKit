import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {sphereHeight as sphere,torusHeight as torus} from '../../js/topology/morse-height.js'
function near(x,s){const y=Number(s);if(y===0)assert.equal(x===0,true);else assert(Math.abs(x-y)<=5e-12*Math.abs(y),`${x} vs ${y}`)}
test('independent critical point and Hessian fixtures',()=>{
 for(const row of readFileSync(new URL('../fixtures/morse-height.tsv',import.meta.url),'utf8').trim().split('\n')){
  const [lhs,rhs]=row.split('\t'),[s,...v]=lhs.split(','),[R,r,...a]=v.map(Number),q=s==='sphere'?sphere(a):torus(R,r,a),[kind,sum,diff,levels,pts]=rhs.split('|')
  assert.equal(q.kind,kind);assert.equal(q.morse,kind==='isolated');assert.equal(q.indexSignSum,sum==='-'?null:+sum)
  assert.equal(q.saddleSquaredDifference??'-',diff)
  assert.deepEqual(q.levels,levels==='-'?[]:levels.split(';').map(x=>x.split(',')))
  if(kind==='isolated'){
   assert.equal(q.criticalCircles.length,0)
   const p=pts.split(';');assert.equal(q.criticalPoints.length,p.length)
   p.forEach((x,i)=>{const [id,idx,degree,su,sv,...nums]=x.split(','),o=q.criticalPoints[i]
    assert.equal(o.id,id);assert.equal(o.index,+idx);assert.equal(o.localDegree,+degree);assert.deepEqual(o.hessianSigns,[+su,+sv]);[...o.position,o.height,...o.hessianDiagonal].forEach((x,j)=>near(x,nums[j]))})
  }else if(kind==='criticalCircles'){
   assert.equal(q.criticalPoints.length,0);pts.split(';').forEach((x,i)=>{const[id,z,R,h,k,j]=x.split(','),o=q.criticalCircles[i];assert.equal(o.id,id);assert.deepEqual(o.center,[0,0,+z]);assert.equal(o.radius,+R);assert.equal(o.height,+h);assert.equal(o.transverseHessian,+k);assert.equal(o.transverseIndex,+j)})
  }else assert.equal(q.criticalPoints.length+q.criticalCircles.length,0)
 }
})
test('axis and tie, exact guard',()=>{
 const q=torus(5,3,[3,0,4]);assert(q.morse);assert.equal(q.saddleSquaredDifference,'0');assert.equal(q.criticalPoints[1].height,0)
 assert(!torus(5,3,[0,0,1]).morse);assert.equal(sphere([0,0,0]).kind,'constant')
 for(const a of [null,[],Array(3),[1,2,true],[1,2,10001],[1,2,0.5]])assert.throws(()=>sphere(a))
 for(const [R,r] of [[1,1],[2,0],[3,3],[10001,1]])assert.throws(()=>torus(R,r,[1,2,3]))
})
