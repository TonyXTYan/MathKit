import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {su2Multiply,su2Inverse,su2Transport,su2GaugeCertificate,su2Cocycle} from '../../js/geometry/su2-gauge-transport.js';
const rows=readFileSync(new URL('../fixtures/su2-gauge-transport.tsv',import.meta.url),'utf8').trim().split('\n');
const ints=s=>s.split(',').map(Number),qs=s=>s==='-'?[]:s.split(';').map(ints),edges=s=>s.split(';').map(x=>{const [a,b,q]=x.split(':');return [+a,+b,ints(q)];});
test('independent exact complex matrix fixtures',()=>{
 for(const line of rows){const f=line.split('|');
  if(f[0]==='m')assert.deepEqual(su2Multiply(ints(f[1]),ints(f[2])),ints(f[3]),line);
  else if(f[0]==='i')assert.deepEqual(su2Inverse(ints(f[1])),ints(f[2]),line);
  else if(f[0]==='c'){const v=su2Cocycle(ints(f[1]),ints(f[2]),ints(f[3]));assert.deepEqual(v.composed,ints(f[4]),line);assert.equal(v.consistent,!!+f[5]);}
  else if(f[0]==='t'){const v=su2Transport(edges(f[1]),ints(f[2]));assert.deepEqual(v.transport,ints(f[3]),line);assert.deepEqual(v.trace,f[4]==='-'?null:ints(f[4]));assert.deepEqual(v.factors,qs(f[5]));}
  else {const v=su2GaugeCertificate(edges(f[1]),ints(f[2]),qs(f[3]));assert.deepEqual(v.original.transport,ints(f[4]));assert.deepEqual(v.transformed.transport,ints(f[5]));assert.deepEqual(v.expected,ints(f[5]));assert.deepEqual(v.transformedEdges,edges(f[6]));assert.deepEqual(v.transformed.trace,f[7]==='-'?null:ints(f[7]));assert.deepEqual(v.transformed.factors,qs(f[8]));assert.equal(v.covariance,true);assert.equal(v.traceInvariant,v.original.closed?true:null);}
 }
});
test('orientation, cap, exact sign and invalid guards',()=>{
 const i=[0,1,0,0,1],j=[0,0,1,0,1],id=[1,0,0,0,1],q=[3,4,0,0,5];
 assert.deepEqual(su2Multiply(i,j),[0,0,0,1,1]);assert.deepEqual(su2Multiply(j,i),[0,0,0,-1,1]);
 assert.deepEqual(su2Transport([[0,1,q]],[0,1,0]).transport,id);
 assert.deepEqual(su2Transport([], [15]).trace,[2,1]);
 let p=id;for(let n=0;n<11;n++)p=su2Multiply(q,p);assert.equal(p[4],5**11);assert.throws(()=>su2Multiply(q,p));
 const bad=[()=>su2Inverse([1,1,0,0,1]),()=>su2Inverse([1,0,0,0,-1]),()=>su2Inverse(Array(5)),()=>su2Transport([[0,0,id]],[0]),()=>su2Transport([[0,1,id],[1,0,id]],[0,1]),()=>su2Transport([], [0,1]),()=>su2Transport([],Array(2)),()=>su2Transport([],Array(34).fill(0)),()=>su2GaugeCertificate([[0,1,id]],[0],[id]),()=>su2GaugeCertificate([], [0],Array(1))];for(const f of bad)assert.throws(f);
});
