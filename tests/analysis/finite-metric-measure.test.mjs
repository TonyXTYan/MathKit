import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import * as api from '@tonyxtyan/mathkit/analysis';
test('independent exact finite metric/measure fixtures',()=>{
  for(const line of fs.readFileSync(new URL('./finite-metric-measure-fixtures.tsv',import.meta.url),'utf8').trim().split('\n')){
    const [op,as,ws]=line.split('\t'),a=as.split(',').map(Number),want=ws?ws.split(',').map(Number):[],n=a[0],n2=(op==="contract"||op==="cauchy")?n*n:0;
    let got;
    if(op==='metric')got=api.finiteMetricCheck(n,a.slice(1));
    else if(op==='ball')got=api.finiteMetricBall(n,a.slice(5),a[1],a[2],a[3],!!a[4]);
    else if(op==='contract'){const r=api.finiteMetricContraction(n,a.slice(4,4+n2),a.slice(4+n2),a[1],a[2],a[3]);got=[+r.valid,r.fixed??-1,r.witness.length,...r.witness,r.orbit.length,...r.orbit,...r.distances];}
    else if(op==='cauchy'){const r=api.finiteMetricCauchyTail(n,a.slice(4,4+n2),a.slice(4+n2),a[1],a[2]);got=[r.first,...r.diameters];}
    else if(op==='measure')got=[api.finiteAtomicMeasure(a.slice(1,1+n),a.slice(1+n))];
    else if(op==='integral'){const r=api.finiteAtomicIntegral(a.slice(2,2+n),a.slice(2+n,2+2*n),a.slice(2+2*n));got=[r.mass,r.integral,r.l1,r.levels.length,...r.levels.flatMap(l=>[l.value,l.mass,l.indices.length,...l.indices])];}
    else if(op==='deviation'){const r=api.finiteAtomicDeviation(a.slice(3,3+n),a.slice(3+n,3+2*n),a.slice(3+2*n),a[1],a[2]);got=[r.badMass,r.l1,r.essentialMax,r.pointwiseMax,...r.bad];}
    else if(op==='product'){const m=a[1],r=api.finiteAtomicProductIntegral(a.slice(2,2+n),a.slice(2+n,2+n+m),a.slice(2+n+m));got=[r.direct,r.rowTotal,r.colTotal,...r.rows,...r.columns];}
    else got=[api.finiteObservedTailBelow(a.slice(1),n)];
    assert.deepEqual(got,want,line);
  }
});
test('bounded domains, strict inequalities and null atoms',()=>{
  const d=[0,1,1,0];
  for(const call of [()=>api.finiteMetricCheck(0,[]),()=>api.finiteMetricCheck(2,[0,1,1,NaN]),()=>api.finiteMetricCheck(2,[0,-1,1,0]),()=>api.finiteMetricCheck(2,[0,1,1,0.5]),()=>api.finiteMetricBall(2,[0,0,0,0],0,1,1,false),()=>api.finiteMetricBall(2,d,0,1,0,false),()=>api.finiteMetricBall(2,d,0,1,1,0),()=>api.finiteMetricContraction(2,d,[0,1],0,1,1),()=>api.finiteMetricContraction(2,d,[0,2],0,0,1),()=>api.finiteMetricCauchyTail(2,d,[],1,1),()=>api.finiteAtomicMeasure([1,1],[0,0]),()=>api.finiteAtomicIntegral([1],[1000001],[0]),()=>api.finiteAtomicDeviation([1],[0],[1],0,1),()=>api.finiteAtomicProductIntegral([1001],[1],[1]),()=>api.finiteObservedTailBelow([1],0)])assert.throws(call,RangeError);
  assert.deepEqual(api.finiteMetricBall(2,d,0,1,1,false),[0]);
  assert.deepEqual(api.finiteMetricBall(2,d,0,1,1,true),[0,1]);
  assert.deepEqual(api.finiteAtomicDeviation([0],[0],[1],1,1),{badMass:0,l1:0,essentialMax:0,pointwiseMax:1,bad:[0]});
  assert.equal(api.finiteObservedTailBelow([2,1,2],2),3);
});
