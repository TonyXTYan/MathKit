import test from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {smithNormalForm,integralChainHomology} from '../../js/algebra/integral-homology-smith.js';
const rows=readFileSync(new URL('../fixtures/integral-homology-smith.tsv',import.meta.url),'utf8').trim().split('\n'),vals=s=>s==='-'?[]:s.split(',').map(Number);
const mat=(r,c,data)=>({rows:r,cols:c,data:data.map(BigInt)});
const big=a=>mat(a.rows,a.cols,a.data);
function mm(a,b){assert.equal(a.cols,b.rows);const x=[];for(let i=0;i<a.rows;i++)for(let j=0;j<b.cols;j++){let s=0n;for(let k=0;k<a.cols;k++)s+=a.data[i*a.cols+k]*b.data[k*b.cols+j];x.push(s);}return {rows:a.rows,cols:b.cols,data:x};}
function eye(n){return mat(n,n,Array.from({length:n*n},(_,i)=>+(Math.floor(i/n)===i%n)));}
function verify(s,a){
 const d=big(s.diagonalMatrix),u=big(s.rowTransform),ui=big(s.rowInverse),v=big(s.columnTransform),vi=big(s.columnInverse);
 assert.deepEqual(mm(mm(u,a),v),d);assert.deepEqual(mm(u,ui),eye(a.rows));assert.deepEqual(mm(ui,u),eye(a.rows));assert.deepEqual(mm(v,vi),eye(a.cols));assert.deepEqual(mm(vi,v),eye(a.cols));
 const b={...a,data:a.data.slice()};for(const op of s.operations){const i=op.target,j=op.source,q=BigInt(op.multiple);
  if(op.kind==='row-swap')for(let k=0;k<b.cols;k++){const x=i*b.cols+k,y=j*b.cols+k;[b.data[x],b.data[y]]=[b.data[y],b.data[x]];}
  else if(op.kind==='column-swap')for(let k=0;k<b.rows;k++){const x=k*b.cols+i,y=k*b.cols+j;[b.data[x],b.data[y]]=[b.data[y],b.data[x]];}
  else if(op.kind==='row-add')for(let k=0;k<b.cols;k++)b.data[i*b.cols+k]+=q*b.data[j*b.cols+k];
  else if(op.kind==='column-add')for(let k=0;k<b.rows;k++)b.data[k*b.cols+i]+=q*b.data[k*b.cols+j];
  else if(op.kind==='row-negate')for(let k=0;k<b.cols;k++)b.data[i*b.cols+k]=-b.data[i*b.cols+k];
  else assert.fail('bad operation');
 }assert.deepEqual(b,d);assert.ok(s.certificateValid);
}
test('independent Smith invariants, replay and integral homology',()=>{
 for(const l of rows){const f=l.split('|');
 if(f[0]==='s'){const r=+f[1],c=+f[2],a=vals(f[3]),v=smithNormalForm(r,c,a);assert.deepEqual(v.diagonal,vals(f[4]),l);verify(v,mat(r,c,a));}
 else if(f[0]==='x'){assert.throws(()=>smithNormalForm(+f[1],+f[2],vals(f[3])),/cap/);}
 else{const p=+f[1],n=+f[2],q=+f[3],a=vals(f[4]),b=vals(f[5]),v=integralChainHomology(p,n,q,a,b),lo=mat(p,n,a),up=mat(n,q,b);
 assert.equal(v.rankLower,+f[6]);assert.equal(v.rankUpper,+f[7]);assert.equal(v.freeRank,+f[8]);assert.deepEqual(v.torsion,vals(f[9]),l);verify(v.lowerSmith,lo);verify(v.quotientSmith,big(v.imageCoordinates));
 assert.ok(mm(lo,big(v.kernelBasis)).data.every(x=>x===0n));assert.ok(mm(lo,big(v.quotientGenerators)).data.every(x=>x===0n));
 for(const z of v.relations)assert.deepEqual(mm(up,mat(q,1,z.witness)).data,z.generator.map(x=>BigInt(x)*BigInt(z.order)));
 assert.ok(v.certificateValid);
 }
 }
});
test('zero dimensions, divisibility repair and malformed inputs',()=>{
 assert.deepEqual(smithNormalForm(2,2,[2,0,0,3]).diagonal,[1,6]);
 assert.deepEqual(integralChainHomology(0,1,1,[],[2]).torsion,[2]);
 assert.equal(integralChainHomology(0,3,0,[],[]).freeRank,3);
 for(const f of [()=>smithNormalForm(6,1,Array(6).fill(0)),()=>smithNormalForm(2,2,[1]),()=>smithNormalForm(1,1,[33]),()=>smithNormalForm(1,1,Array(1)),()=>smithNormalForm(1,1,[true]),()=>integralChainHomology(1,1,1,[1],[1])])assert.throws(f);
});
