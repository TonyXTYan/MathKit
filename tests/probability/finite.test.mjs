import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as P from '../../js/probability/index.js';

const rows=readFileSync(new URL('../probability-fixtures.tsv',import.meta.url),'utf8').split('\n').filter(l=>l&&!l.startsWith('#')).map(l=>l.split('\t'));
const list=t=>t.split(',').map(x=>x==='null'?null:Number(x));
const matrix=t=>t.split(';').map(list);
function near(a,b){if(a===null||b===null)assert.equal(a,b);else assert.ok(Math.abs(a-b)<=1e-12*Math.max(1,Math.abs(b)),`${a} != ${b}`);}
function vec(a,b){assert.equal(a.length,b.length);a.forEach((x,i)=>near(x,b[i]));}
test('30 exact-reference finite probability and Markov fixtures',()=>{
  for(const [kind,...r] of rows){
    if(kind==='pmf'){
      const [xs,w,p,c,m,v,t,C,u,Q]=r,s=list(xs),a=list(w);
      vec(P.finitePMF(s,a),list(p));vec(P.finiteCDF(s,a),list(c));
      const {mean,variance}=P.finiteMoments(s,a);near(mean,Number(m));near(variance,Number(v));
      near(P.cdfAt(s,a,Number(t)),Number(C));near(P.quantile(s,a,Number(u)),Number(Q));
    }else if(kind==='sample'){
      const [xs,w,seed,n,values,final]=r,got=P.seededSamples(list(xs),list(w),Number(seed),Number(n));
      assert.deepEqual(got.values,list(values));assert.equal(got.seed,Number(final));
    }else if(kind==='bin'){
      const [n,p,w]=r,got=P.binomialPMF(Number(n),Number(p));
      assert.deepEqual(got.support,Array.from({length:Number(n)+1},(_,i)=>i));vec(got.probabilities,list(w));
    }else if(kind==='chain'){
      const [m,p,n,result,period,pi,target,times]=r,T=matrix(m);
      vec(P.markovPropagate(T,list(p),Number(n)),list(result));
      const cls=P.classifyMarkov(T);
      assert.equal(cls.irreducible,period!=='null');assert.equal(cls.period,period==='null'?null:Number(period));
      assert.equal(cls.aperiodic,period==='null'?null:Number(period)===1);
      if(pi==='null')assert.throws(()=>P.stationaryDistribution(T),RangeError);
      else {const stationary=P.stationaryDistribution(T);vec(stationary,list(pi));vec(P.markovStep(T,stationary),stationary);}
      vec(P.hittingTimes(T,Number(target)),list(times));
    }else if(kind==='path'){
      const [m,start,seed,n,states,final]=r,got=P.markovPath(matrix(m),Number(start),Number(seed),Number(n));
      assert.deepEqual(got.states,list(states));assert.equal(got.seed,Number(final));
    }else if(kind==='stats'){
      const [xs,n,m,v,e]=r,got=P.sampleStatistics(list(xs));
      vec([got.count,got.mean,got.variance,got.standardError],[Number(n),Number(m),...list(v+','+e)]);
    }else assert.fail(kind);
  }
});
test('mass, empirical uncertainty, scale and rare transitions',()=>{
  const p=P.finitePMF([0,1],[1e308,1e308]);vec(p,[.5,.5]);
  const moments=P.finiteMoments([-1e150,1e150],[1,1]);near(moments.mean,0);near(moments.variance,1e300);
  const bin=P.binomialPMF(100,.4),vm=P.finiteMoments(bin.support,bin.probabilities);near(vm.mean,40);near(vm.variance,24);
  const simulation=P.seededSamples([0,1],[1,3],42,20000),stats=P.sampleStatistics(simulation.values);
  assert.equal(simulation.values.reduce((a,b)=>a+b,0),14979);assert.equal(simulation.seed,3974182858);
  assert.ok(Math.abs(stats.mean-.75)<=5*Math.sqrt(.75*.25/stats.count));near(stats.standardError,Math.sqrt(stats.variance/stats.count));
  const v=P.markovPropagate([[.8,.2],[.3,.7]],[1,0],100);vec(v,[.6,.4]);
  vec(P.hittingTimes([[1,1e-20],[0,1]],1),[1e20,0]);
  assert.equal(P.quantile([0,1],[1,1e-16],1),1); // endpoint of positive support, even if rounded CDF saturates early.
  assert.deepEqual(P.seededSamples([0,1],[1,0],7,0),{values:[],seed:7});
});
test('reject invalid probability and Markov inputs',()=>{
  const bad=[
    ()=>P.finitePMF([0,0],[1,1]),()=>P.finitePMF([1,0],[1,1]),()=>P.finitePMF([0,1],[1]),
    ()=>P.finitePMF([0,1],[0,0]),()=>P.finitePMF([0,1],[-1,1]),()=>P.finitePMF([0,1],[,1]),
    ()=>P.finitePMF([0,1],[Number.MIN_VALUE,Number.MAX_VALUE]),()=>P.finiteMoments([-1e308,1e308],[1,1]),
    ()=>P.quantile([1],[1],1.1),()=>P.seededSamples([1],[1],-1,2),()=>P.nextSeed(2**32),()=>P.nextSeed(1.5),
    ()=>P.seededSamples([1],[1],1,1000001),()=>P.sampleStatistics([]),()=>P.binomialPMF(513,.5),()=>P.binomialPMF(5,1.1),
    ()=>P.markovStep([[.1,.2],[.3,.7]],[1,0]),()=>P.markovStep([[1,0],[0,1]],[1,1]),
    ()=>P.markovStep([[1,0],[0]],[1,0]),()=>P.markovStep([[1,0],[0,-1]],[1,0]),
    ()=>P.markovPropagate([[1]],[1],10001),()=>P.markovPath([[1]],1,0,1),()=>P.hittingTimes([[1]],1),
  ];
  bad.forEach(f=>assert.throws(f,RangeError));
});

test('centred moments preserve small variance at huge offsets and reject under-resolved scales',()=>{
  const a=1e16, b=a+2;
  const m=P.finiteMoments([a,b],[1,1]);near(m.variance,1);
  near(P.finiteMoments([a,b],[1,3]).variance,.75);
  near(P.finiteMoments([-1e308,a,b,1e308],[0,1,1,0]).variance,1);
  for (const v of [[a,b],[b,a]]) {
    const s=P.sampleStatistics(v);near(s.variance,2);near(s.standardError,1);
  }
  const s=P.sampleStatistics([a,a]);assert.equal(s.variance,0);assert.equal(s.standardError,0);
  const rare=P.finiteMoments([0,1e150],[1,1e-20]);
  assert.ok(Math.abs(rare.mean/1e130-1)<1e-12);near(rare.variance,1e280);
  for (const tiny of [Number.MIN_VALUE,3*Number.MIN_VALUE]) {
    assert.throws(()=>P.finitePMF([0,1],[2,tiny]),/under-resolved/);
    assert.throws(()=>P.finiteMoments([0,1e162],[2,tiny]),/under-resolved/);
  }
  assert.throws(()=>P.binomialPMF(1,Number.MIN_VALUE),/under-resolved/);
  assert.throws(()=>P.finiteMoments([0,1e-162],[1,1]),/Variance is under-resolved/);
  assert.throws(()=>P.sampleStatistics([0,1e-162]),/Variance is under-resolved/);
});
