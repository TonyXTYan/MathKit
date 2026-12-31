import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {shortestPathCertificate as solve,verifyShortestPathCertificate as verify} from '../../js/analysis/shortest-path.js'
const vec=s=>s.split(',').map(x=>x==='-'?null:Number(x))
test('independent exact shortest-path fixtures and witnesses',()=>{
 for(const l of readFileSync(new URL('../fixtures/shortest-path.tsv',import.meta.url),'utf8').trim().split('\n')){
  const [ns,es,ds,ps,os]=l.split('\t'),[n,s]=vec(ns),e=es==='-'?[]:es.split(';').map(vec),r=solve(n,e,s)
  assert.deepEqual(r.distances,vec(ds));assert.deepEqual(r.parents,vec(ps));assert.deepEqual(r.settledOrder,vec(os));assert(verify(n,e,s,r.distances,r.parents))
  r.paths.forEach((p,v)=>{if(r.distances[v]===null){assert.equal(p,null);return}assert.equal(p.vertices[0],s);assert.equal(p.vertices.at(-1),v);assert.equal(new Set(p.vertices).size,p.vertices.length)
   assert.equal(p.edgeIds.reduce((w,i,j)=>{assert.deepEqual(e[i].slice(0,2),p.vertices.slice(j,j+2));return w+e[i][2]},0),r.distances[v])})
 }
})
test('alternate certificates, false distances, disconnected and zero cycle',()=>{
 const e=[[0,1,0],[0,2,0],[1,2,0],[2,1,0],[1,1,0]]
 assert(verify(4,e,0,[0,0,0,null],[null,0,1,null]))
 assert(verify(4,e,0,[0,0,0,null],[null,0,2,null]))
 for(const [d,p] of [[[0,0,0,null],[null,3,2,null]],[[0,0,0,null],[null,4,1,null]],[[0,null,0,null],[null,null,1,null]],[[0,0,0,0],[null,0,1,null]],[[0,1,0,null],[null,0,1,null]],[[0,0,0,null],[null,9,1,null]]])assert(!verify(4,e,0,d,p))
 for(const args of [[0,[],0],[33,[],0],[2,[[0,1,-1]],0],[2,[[0,1,1000001]],0],[2,[[0,1,true]],0],[2,Array(1),0],[2,[[0,1,0]],2]]){assert.throws(()=>solve(...args));assert(!verify(...args,[],[]))}
})
