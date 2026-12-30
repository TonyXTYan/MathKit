import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {deltaScattering,deltaPole} from '../../js/analysis/index.js';
const arr=s=>s.split(',').map(Number);
test('exact SymPy scattering/resolvent fixtures',()=>{
  for(const line of readFileSync(new URL('../fixtures/delta-scattering.txt',import.meta.url),'utf8').trim().split('\n')){
    const p=line.split('|'),r=arr(p[3]),t=arr(p[4]),m=arr(p[5]),ps=p[10].split(';');
    const pole=p[10]==='none'?null:{poleImag:arr(ps[0]),bound:ps.length===3,boundEnergy:ps.length===3?arr(ps[1]):null,boundNormSquared:ps.length===3?arr(ps[2]):null};
    assert.deepEqual(deltaScattering(+p[0],+p[1],+p[2]),{reflection:r,transmission:t,scattering:[[r,t],[t,r]],transfer:[[m.slice(0,3),m.slice(3,6)],[m.slice(6,9),m.slice(9,12)]],flux:arr(p[6]),greenFree:arr(p[7]),greenOrigin:arr(p[8]),greenCorrection:arr(p[9]),pole});
    assert.deepEqual(deltaPole(+p[1],+p[2]),pole);
  }
});
test('threshold, exact integer domain and free limit',()=>{
 for(const a of [[0,1,1],[-1,1,1],[1,0,0],[1,0,-1],[10001,0,1],[1,10001,1],[1,1,10001],[1.5,1,1],[true,1,1],[1,NaN,1]])assert.throws(()=>deltaScattering(...a));
 for(const a of [[true,1],[0,0],[10001,1],[1,1.5]])assert.throws(()=>deltaPole(...a));
 assert.deepEqual(deltaScattering(1,-0,1).greenCorrection,[0,0,8]);
 assert.equal(deltaPole(0,1),null);
 assert.equal(deltaPole(1,1).bound,false);
});
