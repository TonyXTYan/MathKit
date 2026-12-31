import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {sturmRootCount,isolateSturmRoots} from '../../js/analysis/sturm-root-isolation.js';
const lines=readFileSync(new URL('../fixtures/sturm-root-isolation.tsv',import.meta.url),'utf8').trimEnd().split('\n');
const ints=s=>s.split(',').map(Number),rat=s=>s.split('/').map(Number),rp=a=>a.join('/');
test('exact independent Sturm counts, signs and isolation',()=>{
 for(const line of lines){const f=line.split('|'),c=ints(f[1]);
 if(f[0]==='c'){const v=sturmRootCount(c,...rat(f[2]),...rat(f[3]));
 assert.deepEqual([v.squareFreeCoefficients.join(','),v.gcdCoefficients.join(','),v.sturmChain.map(x=>x.join(',')).join(';'),v.leftLimitSigns.join(','),v.rightLimitSigns.join(','),[v.leftVariation,v.rightVariation,v.openCount,+v.leftRoot,+v.rightRoot,v.closedCount].join(',')],f.slice(4),line);
 }else{const v=isolateSturmRoots(c,...f.slice(2,5).map(Number));assert.equal(v.closedCount,+f[5]);assert.equal(v.points.map(x=>rp(x.point)+':'+x.multiplicity).join(';'),f[6],line);assert.equal(v.intervals.map(x=>rp(x.left)+':'+rp(x.right)+':'+x.openCount).join(';'),f[7],line);assert.ok(v.certificateValid);}
 }
});
test('cluster and exact-domain refusals',()=>{const v=isolateSturmRoots([1,-1000,1000],0,2,1);assert.equal(v.status,'unresolved-clusters');assert.equal(v.intervals[0].openCount,2);
for(const f of [()=>sturmRootCount([0],0,1,1,1),()=>sturmRootCount([1],0,0,1,1),()=>sturmRootCount([1],0,1,17,1),()=>sturmRootCount([1],0,1,0,1),()=>sturmRootCount(Array(2),0,1,1,1),()=>isolateSturmRoots([1],0,1,17)])assert.throws(f);});
