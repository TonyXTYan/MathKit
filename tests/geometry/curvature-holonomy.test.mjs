import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {warpedMetric as M,warpedParallelTransport as P,gaugeHolonomy as G} from '../../js/geometry/index.js';
const fmt=x=>x===null?'null':typeof x==='boolean'?String(Number(x)):String(x);
const rows=d=>Object.values(d).map(v=>(Array.isArray(v)?v:[v]).map(fmt).join(','));
const ints=s=>s.split(',').map(Number);
const points=s=>{const a=ints(s);return Array.from({length:a.length/2},(_,i)=>a.slice(2*i,2*i+2));};
test('150 exact independent symbolic fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/curvature-holonomy.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,150);
 for(const line of lines){const f=line.split('|'),n=f[0]==='G'?5:4;const a=ints(f[1]);let r;
 if(f[0]==='M')r=M(a,Number(f[2]),Number(f[3]));else if(f[0]==='P')r=P(a,points(f[2]),Number(f[3]));else r=G(a,ints(f[2]),points(f[3]),Number(f[4]));
 assert.deepEqual(rows(r),f.slice(n),line);}
});
test('strict bounds, singular warp interior, orientation and open path',()=>{
 for(const x of [Infinity,NaN,1.5,true,17])assert.throws(()=>M([1,0,0],x,1),RangeError);
 for(const s of [0,17,true,1.5])assert.throws(()=>M([1,0,0],0,s),RangeError);
 assert.throws(()=>M([0,1,0],0,1),RangeError);assert.throws(()=>M([1,0,true],0,1),RangeError);
 assert.throws(()=>P([0,0,1],[[-1,0],[1,0]],1),RangeError);
 assert.throws(()=>P([-1,0,1],[[-2,0],[2,0]],1),RangeError);
 assert.throws(()=>P([1,0,0],[[0,0]],1),RangeError);
 assert.throws(()=>P([1,0,0],Array(34).fill([0,0]),1),RangeError);
 assert.throws(()=>G([0,0,0,0,1,0],[0,0,0,0,0,0],[[0,0],[17,0]],1),RangeError);
 const path=[[0,0],[1,0],[1,1],[0,1],[0,0]];
 assert.equal(P([1,0,1],path,1).angle,'-2');
 assert.equal(P([1,0,1],path.slice().reverse(),1).angle,'2');
 assert.equal(P([1,0,1],path.slice(0,-1),1).curvatureFlux,null);
 assert.equal(G([0,0,0,0,1,0],[1,2,3,4,5,6],path,1).gaugedPhase,'1');
});
