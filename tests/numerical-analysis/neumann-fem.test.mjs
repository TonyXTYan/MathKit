import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {neumannFem1D as solve} from '../../js/numerical-analysis/neumann-fem.js'
const rows=a=>a.map(x=>x.join(',')).join(';')
function encode(q){
 const a=[rows(q.elementLoads),q.stiffnessDiagonal,q.stiffnessOffDiagonal,q.sourceLoads,q.boundaryLoads,q.loads,q.sourceIntegral,q.compatibilityResidual??'-',+q.constantNullspace,+q.compatible]
 const s=q.solution
 if(!s)return [...a,'-'].join('|')
 a.push(s.values,s.slopes,s.weakResidual,s.mean,s.strainEnergy,s.work,s.energy,rows(s.referenceCells),s.referenceDerivatives,s.referenceMean,s.meanZeroReferenceShift??'-',s.derivativeErrorSquared,s.referenceEnergyPrediction)
 const t=s.trial
 a.push(...(t?[t.energy,t.energyGap,t.variationEnergy,t.mean,t.weakResidual]:['-']))
 return a.join('|')
}
test('independent dense exact and continuous reference fixtures',()=>{
 for(const line of readFileSync(new URL('../fixtures/neumann-fem.tsv',import.meta.url),'utf8').trim().split('\n')){
  const [mode,l,r,f,t,expected]=line.split('\t')
  assert.equal(encode(solve(f.split(',').map(Number),mode,+l,+r,t==='-'?null:t.split(',').map(Number))),expected)
 }
})
test('pure Neumann nullspace, mean gauge, invalid inputs',()=>{
 const x=solve([0,0],'NN',0,0,[1000,1000]);assert.equal(x.solution.mean,'0');assert.equal(x.solution.trial.energyGap,'0');assert.equal(x.solution.trial.mean,'1000')
 const bad=solve([1,1],'NN',0,0);assert.equal(bad.solution,null);assert.equal(bad.compatibilityResidual,'1')
 for(const args of [[[],'NN',0,0],[Array(2),'NN',0,0],[[1,true],'NN',0,0],[[1,1001],'NN',0,0],[[1,1],'DD',0,0],[[1,1],'DN',0,0,[1,2]],[[1,1],'ND',0,0,[0,1]]])assert.throws(()=>solve(...args))
})
