import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {burgersRusanovStep,spectralProductAlias,boundaryLayerProfile} from '../../js/numerical-analysis/index.js';
const nums=s=>s.split(',').map(Number),pairs=s=>{const a=nums(s);return Array.from({length:a.length/2},(_,i)=>a.slice(2*i,2*i+2));};
const csv=a=>a.join(',');
const burg=r=>[r.maxSpeed,r.courant,csv(r.fluxes),csv(r.next),r.massBefore,r.massAfter,r.entropyBefore,r.entropyAfter,r.totalVariationBefore,r.totalVariationAfter];
const alias=r=>[String(r.band),String(r.grid),csv(r.full.flat()),csv(r.retained.flat()),csv(r.aliased.flat()),csv(r.difference.flat()),String(r.collisionCount),String(+r.safePadding),String(+r.aliasFree)];
const close=(x,y)=>Number.isFinite(x)&&Math.abs(x-y)<=(Math.abs(y)>=2**-1022?3e-12*Math.abs(y):2e-320);
test('independent exact finite volume and spectral products; analytic layer checkpoints',()=>{
 for(const line of readFileSync(new URL('../fixtures/conservative-spectral.txt',import.meta.url),'utf8').trimEnd().split('\n')){
  const f=line.split('|');
  if(f[0]==='B')assert.deepEqual(burg(burgersRusanovStep(nums(f[1]),+f[2],+f[3],+f[4])),f.slice(5));
  else if(f[0]==='A')assert.deepEqual(alias(spectralProductAlias(pairs(f[1]),pairs(f[2]),+f[3])),f.slice(4));
  else {const r=boundaryLayerProfile(+f[1],+f[2],+f[3]);
   assert.deepEqual([r.epsilon,r.layerStart,r.cellsPerLayer,String(r.fullCells)],f.slice(4,8));
   const idx=nums(f[8]),ref=nums(f[9]);assert.ok(ref.every((v,i)=>close(r.samples[idx[i]],v)),line.slice(0,100));
   assert.equal(r.samples.length,+f[3]+1);assert.equal(r.samples[0],0);assert.equal(r.samples.at(-1),1);
   assert.ok(r.samples.every((v,i)=>Number.isFinite(v)&&v>=0&&v<=1&&(!i||v>=r.samples[i-1])));
  }
 }
});
test('bounded domains, exact CFL and explicit alias counterexample',()=>{
 assert.throws(()=>burgersRusanovStep([-8,8],1,2,8),RangeError);
 assert.throws(()=>burgersRusanovStep([0,9],1,0,1),RangeError);
 assert.throws(()=>burgersRusanovStep([0,,1],1,0,1),RangeError);
 assert.throws(()=>burgersRusanovStep([0,1],0,0,1),RangeError);
 assert.throws(()=>burgersRusanovStep([0,1],1,0,0),RangeError);
 assert.throws(()=>spectralProductAlias([[1,0],[1,0]],[[1,0],[1,0]],3),RangeError);
 assert.throws(()=>spectralProductAlias([[17,0]],[[1,0]],1),RangeError);
 assert.throws(()=>spectralProductAlias([[0,0],[0,0],[1,0]],[[0,0],[0,0],[1,0]],2),RangeError);
 assert.throws(()=>boundaryLayerProfile(0,1,2),RangeError);
 assert.throws(()=>boundaryLayerProfile(2,1,2),RangeError);
 assert.throws(()=>boundaryLayerProfile(1,1,4097),RangeError);
 const a=[[0,0],[0,0],[1,0]];
 assert.deepEqual(spectralProductAlias(a,a,3).aliased,[[1,0],[0,0],[0,0]]);
 assert.ok(spectralProductAlias(a,a,4).safePadding&&spectralProductAlias(a,a,4).aliasFree);
});
