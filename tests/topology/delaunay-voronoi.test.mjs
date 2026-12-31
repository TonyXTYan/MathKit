import {test} from 'node:test'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {delaunayVoronoi as d} from '../../js/topology/delaunay-voronoi.js'
function encode(r){
 if(!r.valid)return r.witness.kind+':'+r.witness.indices
 const t=r.triangles.map(t=>t.sites+'@'+[t.center.x,t.center.y,t.radiusSquared].map(x=>x.join('/'))).join(';')
 const e=r.edges.map(e=>e.sites+'@'+e.triangles).join(';')
 const v=r.voronoiEdges.map(v=>v.sites+'@'+(v.type==='segment'?'s:'+v.vertices:'r:'+v.vertex+','+v.direction)).join(';')
 return [t,e,r.hull,v].join('|')
}
test('exact Fraction geometry fixtures',()=>{
 for(const l of readFileSync(new URL('../fixtures/delaunay-voronoi.tsv',import.meta.url),'utf8').trim().split('\n')){
  const [p,e]=l.split('\t');assert.equal(encode(d(p.split(';').map(v=>v.split(',').map(Number)))),e)
 }
})
test('malformed geometry domain refuses',()=>{
 for(const p of [null,[],[[0,0],[1,1],[true,2]],[[0,0],[1,1],[100001,2]],[[0,0],[1,1],[1.2,2]],Array(3),[[0,0],[1,1],Array(2)]])assert.throws(()=>d(p))
})
