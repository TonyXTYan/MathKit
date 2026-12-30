import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {sequenceWitness,checkSequenceWitness,quadraticDelta,pointwisePowerWitness,nonuniformPowerWitness,
  polynomialInnerProductScaled,finiteLegendreProjection,checkQuadraticDelta,checkPointwisePowerWitness} from '../../js/analysis/index.js';
const rows=readFileSync(new URL('../analysis-certificates.tsv',import.meta.url),'utf8').trimEnd().split('\n').map(x=>x.split('\t'));
const vals=s=>s.split(',').map(Number);
test('strict tolerance and exact polynomial projection independent fixtures',()=>{
  for(const [kind,s,extra,want] of rows){
    const v=vals(s);let got;
    switch(kind){
      case 'reciprocal':case 'half-geometric':{
        const n=sequenceWitness(kind,...v);
        assert.equal(checkSequenceWitness(kind,...v,n),true);
        if(n>0)assert.equal(checkSequenceWitness(kind,...v,n-1),false);
        got=String(n);break;
      }
      case 'delta':{const d=quadraticDelta(...v);assert.equal(checkQuadraticDelta(...v,...d),true);got=d.join(',');break;}
      case 'pointwise':{const a=pointwisePowerWitness(...v);assert.equal(checkPointwisePowerWitness(...v,a.n),true);got=[a.limit,a.n].join(',');break;}
      case 'nonuniform':{const a=nonuniformPowerWitness(...v);got=[...a.point,...a.errorLowerBound].join(',');break;}
      case 'inner':got=String(polynomialInnerProductScaled(v,vals(extra)));break;
      case 'projection':{
        const p=finiteLegendreProjection(v,Number(extra));
        assert.equal(p.normSquaredScaled,p.projectionNormSquaredScaled+p.residualNormSquaredScaled);
        assert.ok(p.residualInnerProductsScaled.every(z=>z===0n));
        assert.ok(p.projectionNormSquaredScaled>=0n&&p.residualNormSquaredScaled>=0n);
        got=[p.basisCoefficientsScaled,p.projectedScaled,p.residualScaled,
          [p.normSquaredScaled,p.projectionNormSquaredScaled,p.residualNormSquaredScaled],p.residualInnerProductsScaled].map(x=>x.join(',')).join(';');
        break;
      }
      default:throw Error('unknown fixture');
    }
    assert.equal(got,want,kind+' '+s+' '+extra);
  }
});
test('reject invalid domain and sparse inputs; exact extreme scaled entries',()=>{
  for(const fn of [
    ()=>sequenceWitness('unknown',1,1),()=>sequenceWitness('reciprocal',0,1),
    ()=>sequenceWitness('half-geometric',1,1000001),()=>checkSequenceWitness('half-geometric',1,2,-1),
    ()=>quadraticDelta(1001,0,0,1,2),()=>pointwisePowerWitness(2,1,1,1),
    ()=>nonuniformPowerWitness(0),()=>finiteLegendreProjection([],1),()=>finiteLegendreProjection([,1],1),
    ()=>finiteLegendreProjection([1],6),()=>polynomialInnerProductScaled([Infinity],[1]),
    ()=>finiteLegendreProjection([1001],1),()=>finiteLegendreProjection([1.5],1)
  ])assert.throws(fn,RangeError);
  assert.equal(checkQuadraticDelta(0,2,0,1,4,1,1),false);
  assert.equal(checkQuadraticDelta(0,2,0,1,4,1,8),true);
  assert.equal(checkPointwisePowerWitness(1,2,1,10,0),false);
  assert.equal(checkSequenceWitness('half-geometric',1,1000000,1e12),true);
  assert.equal(checkSequenceWitness('reciprocal',1,1000000,999999),false);
  const p=finiteLegendreProjection([1000,-1000,1000,-1000,1000],5);
  assert.ok(p.normSquaredScaled>BigInt(Number.MAX_SAFE_INTEGER));
  assert.deepEqual(p.residualScaled,[0n,0n,0n,0n,0n]);
});
