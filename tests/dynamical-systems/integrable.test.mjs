import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {todaLax,kdvSoliton} from '../../js/dynamical-systems/index.js';
const arr=s=>s.split(',').map(Number),rows=(a,n)=>Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));
const keys=['u','ux','uxx','uxxx','ut','nonlinear','residual','speed','mass','l2','hamiltonian'];
test('exact SymPy Toda and KdV fixtures',()=>{
 for(const l of readFileSync(new URL('../fixtures/integrable.txt',import.meta.url),'utf8').trim().split('\n')){
  const p=l.split('|');
  if(p[0]==='toda'){const a=arr(p[1]),b=arr(p[2]),s=+p[3],n=b.length;assert.deepEqual(todaLax(a,b,s),{L:rows(arr(p[4]),n),B:rows(arr(p[5]),n),Ldot:rows(arr(p[6]),n),aDot:arr(p[7]),bDot:arr(p[8]),scale:s,derivativeScale:s*s,moments:rows(arr(p[9]),5),determinant:arr(p[10])});}
  else assert.deepEqual(kdvSoliton(+p[1],+p[2],+p[3]),Object.fromEntries(keys.map((k,i)=>[k,rows(arr(p[4]),2)[i]])));
 }
});
test('bounds, zero links, centre and tail',()=>{
 for(const x of [[[],[0],1],[[0],[0,0],0],[[101],[0,0],1],[[true],[0,0],1],[[0],[0,NaN],1],[Array(1),[0,0],1]])assert.throws(()=>todaLax(...x));
 for(const x of [[0,0,1],[1,2,1],[1,0,0],[21,0,1],[1,0,21],[1,0.5,1],[true,0,1]])assert.throws(()=>kdvSoliton(...x));
 assert.deepEqual(todaLax([0],[-0,1],1).determinant,[0,1,0,1]);
 assert.deepEqual(kdvSoliton(1,-0,1).ux,[0,1]);assert.deepEqual(kdvSoliton(1,1,1).u,[0,1]);
});
