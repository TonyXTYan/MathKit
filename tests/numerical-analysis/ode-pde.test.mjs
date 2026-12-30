import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import {logisticReference,dampedOscillatorReference,upwindTransport,waveStart,waveStep,laplaceJacobi} from '@tonyxtyan/mathkit/numerical-analysis';
test('independent reference fixtures for ODE and PDE',()=>{
  for(const line of fs.readFileSync(new URL('./ode-pde-fixtures.tsv',import.meta.url),'utf8').trim().split('\n')){
    const [op,...fields]=line.split('\t'),[a,want,tol]=fields.map(v=>v.split(',').map(Number));
    let got;
    if(op==='logistic')got=[logisticReference(...a)];
    else if(op==='oscillator')got=dampedOscillatorReference(...a);
    else if(op==='transport')got=upwindTransport(a.slice(1),a[0]);
    else if(op==='laplace'){const {values,residual}=laplaceJacobi(a.slice(2),a[0],a[1]);got=[...values,residual];}
    else{const [b,c,n]=a,old=a.slice(3,3+n),p=a.slice(3+n),boundary=b?'periodic':'fixed';got=op==='start'?waveStart(p,old,c,boundary):waveStep(old,p,c,boundary);}
    assert.equal(got.length,want.length);
    got.forEach((v,i)=>assert.ok(Math.abs(v-want[i])<=tol[i],line+' actual='+got));
  }
});
test('CFL, finite domains, immutable boundaries and exact fixed points',()=>{
  const p=[0,1,2,3,0],before=p.slice();
  assert.deepEqual(upwindTransport(p,1),[0,0,1,2,3]);
  assert.deepEqual(upwindTransport(p,-1),[1,2,3,0,0]);
  assert.deepEqual(p,before);
  assert.deepEqual(waveStep(p,p,0),p);
  assert.deepEqual(waveStart([2,2,2],[0,0,0],1,'periodic'),[2,2,2]);
  const h=Array.from({length:35},(_,i)=>Math.floor(i/7)**2-(i%7)**2);
  const result=laplaceJacobi(h,5,7);
  assert.deepEqual(result,{values:h,residual:0});
  for(const c of [NaN,Infinity,1.0000001,-1.0000001,true])assert.throws(()=>upwindTransport(p,c));
  for(const c of [NaN,Infinity,1.0000001,-1,Number.MIN_VALUE])assert.throws(()=>waveStep(p,p,c));
  for(const call of [()=>waveStep([1,2,3],[1,2,3],.5),()=>waveStep(p,p,.5,'bad'),()=>waveStart(p,[0,1,0],.5),()=>laplaceJacobi(p,3,3),()=>upwindTransport([1,NaN,2],.5),()=>logisticReference(-.1,1,1),()=>dampedOscillatorReference(1,0,0,1,1)])assert.throws(call);
});
import {rk4Step} from '@tonyxtyan/mathkit/numerical-analysis';
test('existing RK4 converges toward independent logistic and damped reference',()=>{
  for(const [initial,reference,rhs] of [
    [[.2],[logisticReference(.2,1.3,2)],(_t,[x])=>[1.3*x*(1-x)]],
    [[1,.5],dampedOscillatorReference(1,.5,2,.4,2),(_t,[x,v])=>[v,-.8*v-4*x]]
  ]){
    let last=null;
    for(const n of [16,32,64]){
      let y=initial,h=2/n;
      for(let i=0;i<n;i++)y=rk4Step(rhs,i*h,y,h);
      const error=Math.hypot(...y.map((v,i)=>v-reference[i]));
      if(last!==null)assert.ok(last/error>12&&last/error<20);
      last=error;
    }
  }
});
