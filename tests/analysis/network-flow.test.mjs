import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {maxFlowCertificate,verifyMaxFlowCertificate} from '../../js/analysis/index.js';
const ints=s=>s==='-'?[]:s.split(',').map(Number);
const rows=(s,n)=>{const a=ints(s);return Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));};
const aug=s=>s==='-'?[]:s.split('/').map(x=>{const [p,i,d,b]=x.split('~');return {path:ints(p),edgeIds:ints(i),directions:ints(d),bottleneck:Number(b)};});
test('exact maximum flow/cut fixtures and independent verifier',()=>{
 const lines=readFileSync(new URL('../fixtures/network-flow.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,130);
 for(const line of lines){const [a,b,c,d,e,f,g]=line.split('|'),[n,s,t]=ints(a),edges=rows(b,3),r=maxFlowCertificate(n,edges,s,t);
  assert.deepEqual(r.flows,ints(c));assert.deepEqual([r.value,r.cutCapacity],ints(d));assert.deepEqual(r.sourceSide,ints(e));assert.deepEqual(r.cutEdges,ints(f));assert.deepEqual(r.augmentations,aug(g));
  assert.equal(verifyMaxFlowCertificate(n,edges,s,t,r.flows,r.sourceSide,r.value),true);assert.equal(verifyMaxFlowCertificate(n,edges,s,t,r.flows,r.sourceSide,r.value+1),false);
 }
});
test('parallel, reverse edge and forged verifier inputs',()=>{
 const e=[[0,1,1],[0,2,1],[1,3,1],[1,4,1],[2,3,1],[3,5,1],[4,5,1]],r=maxFlowCertificate(6,e,0,5);
 assert.equal(r.value,2);assert.ok(r.augmentations.some(x=>x.directions.includes(-1)));assert.equal(r.flows[2],0);
 const p=[[0,1,3],[0,1,5],[1,0,16]],v=maxFlowCertificate(2,p,0,1);assert.equal(v.value,8);assert.deepEqual(v.flows,[3,5,0]);
 for(const a of [[1,[],0,0],[11,[],0,1],[2,[],0,0],[2,[[0,0,1]],0,1],[2,[[0,1,17]],0,1],[2,[[0,1,-1]],0,1],[2,[[0,1,true]],0,1],[2,[[0,2,1]],0,1],[2,Array(33).fill([0,1,1]),0,1],[2,[[0,1,1.5]],0,1]])assert.throws(()=>maxFlowCertificate(...a),RangeError);
 for(const a of [[2,p,0,1,[4,4,0],[0],8],[2,p,0,1,[3,5,0],[1],8],[2,p,0,1,[3,5,0],[0,0],8],[2,p,0,1,[3,5],[0],8],[2,p,0,1,[3,5,0],[0],7],[2,p,0,1,[3,5,-1],[0],9],[2,p,0,1,[3,5,0],[0],NaN],[3,[[0,1,3],[1,2,3]],0,2,[3,2],[0],3]])assert.equal(verifyMaxFlowCertificate(...a),false);
 assert.equal(maxFlowCertificate(2,Array(32).fill([0,1,16]),0,1).value,512);
});
