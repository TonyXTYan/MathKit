import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {periodicLayeredHomogenization as h} from '../../js/analysis/periodic-homogenization.js';
const ints=s=>s.split(',').map(Number),qs=s=>s.split(',').map(v=>v.split('/'));
const keys=['effectiveConductivity','totalResistance','firstResistanceMoment','reciprocalContrast','initialFlux','effectiveInitialFlux','initialFluxDifference','initialFluxDifferenceBound','uniformErrorBound','maxSampleError'];
const sk=['x','value','effectiveValue','error','flux','resistancePrimitive'];
test('72 independent exact periodic layer problems',()=>{
 for(let k=1;k<=3;k++)for(const line of readFileSync(new URL(`../periodic-homogenization-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const a=line.split('|'),r=h(ints(a[0]),ints(a[1]),...a.slice(2,6).map(Number));assert.deepEqual(keys.map(k=>r[k]),qs(a[6]));assert.equal(r.samples.length,+a[7]);assert.equal(r.segments.length,+a[8]);
 for(const item of a[9].split(';')){const [i,v]=item.split(':');assert.deepEqual(sk.map(k=>r.samples[+i][k]),qs(v));}
 for(const item of a[10].split(';')){const [i,v]=item.split(':'),x=v.split(','),s=r.segments[+i];assert.deepEqual([s.period,s.phase,s.start,s.end,s.conductivity],x.slice(0,5).map(Number));assert.deepEqual([s.gradientStart,s.gradientEnd,s.fluxBalanceResidual],x.slice(5).map(v=>v.split('/')));}
 assert.ok(r.certificateValid);
 }
});
test('Guards, constant medium and zero force homogenization',()=>{
 for(const v of [[[],[],1,0,1,0],[[1],[2],1,0,1,0],[[1,2],[0,3],1,0,1,0],[[1,2],[2,65],1,0,1,0],[[17,1],[2,3],1,0,1,0],[[1,2],[2,3],65,0,1,0],[[1,2],[2,3],1,true,1,0],[Array(2),[2,3],1,0,1,0]])assert.throws(()=>h(...v));
 const r=h([1,2,3],[5,5,5],64,-1000,1000,1000);assert.deepEqual(r.uniformErrorBound,['0','1']);assert.deepEqual(r.maxSampleError,['0','1']);assert.deepEqual(r.effectiveConductivity,['5','1']);
 const a=h([1,1],[2,4],2,0,1,0),b=h([1,1],[2,4],4,0,1,0);assert.deepEqual(a.maxSampleError,['1','12']);assert.deepEqual(b.maxSampleError,['1','24']);assert.deepEqual(a.initialFlux,b.initialFlux);
});
