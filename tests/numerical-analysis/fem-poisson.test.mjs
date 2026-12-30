import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {poissonFem1D} from '../../js/numerical-analysis/index.js';
const nums=s=>s.split(',').map(Number);
function fields(a){let t=a.trial;return [a.elementStiffness,a.elementLoads.flat(),a.stiffnessDiagonal,a.stiffnessOffDiagonal,a.loads,a.values,a.slopes,a.weakResidual,[a.energy],[t.energy],[t.gap],[t.variationEnergy],t.weakResidual].map(x=>x.join(','));}
test('exact FEM agrees with independently integrated and dense-solved hats',()=>{
 for(const line of readFileSync(new URL('../fixtures/fem-poisson.tsv',import.meta.url),'utf8').trimEnd().split('\n')){
  const [k,m,f,l,r,t,...expected]=line.split('|');const result=poissonFem1D(nums(m),nums(f),+l,+r,k,nums(t));assert.deepEqual(fields(result),expected);
 }
});
test('boundary and mesh guards, optional trial, exact affine and flux',()=>{
 assert.deepEqual(poissonFem1D([0,2],[0,0,0],0,2).values,['0','2']);
 assert.deepEqual(poissonFem1D([0,2],[1,0,0],0,0,'flux').values,['0','2']);
 assert.equal(poissonFem1D([0,1],[0,0,0],0,1).trial,null);
 for(const args of [[[0,0],[0,0,0],0,0],[[1,0],[0,0,0],0,0],[[0,9],[0,0,0],0,0],[[0,1],[9,0,0],0,0],[[0,1],[0,0,0],true,0],[[0,1],[0,0,0],0,17],[[0,1],[0,0,0],0,0,'foo'],[[0,1],[0,0,0],0,1,'dirichlet',[0,0]],[[0,,1],[0,0,0],0,0]])
   assert.throws(()=>poissonFem1D(...args),RangeError);
});
