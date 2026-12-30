import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { exactLinearSystem, exactMap2 } from '@tonyxtyan/mathkit/linear-algebra';
const list=s=>s?s.split(','):[];
const rows=s=>s?s.split(';').map(list):[];
test('42 independent exact SymPy rectangular certificates',()=>{
  for(const line of readFileSync(new URL('./exact-fixtures.txt',import.meta.url),'utf8').trim().split('\n')){
    const [a,b,p,k,part,r,e,w,ops]=line.split('|');
    const A=rows(a).map(r=>r.map(Number)), B=list(b).map(Number);
    const got=exactLinearSystem(A,B), pivots=list(p).map(Number);
    assert.deepEqual(got,{
      rank:pivots.length,pivots,free:A[0].map((_,i)=>i).filter(i=>!pivots.includes(i)),
      operations:rows(ops),kernel:rows(k),particular:part==='-'?null:list(part),reduced:rows(r),left:rows(e),witness:w==='-'?null:list(w)
    },line);
  }
});
test('exact map orientation, singularity, composition and area multiplicativity',()=>{
  assert.deepEqual(exactMap2([[0,-2],[1,0]],[2,3]),{image:['-6','2'],determinant:'2'});
  assert.deepEqual(exactMap2([[2,4],[1,2]],[2,3]),{image:['16','8'],determinant:'0'});
  const a=[[2,3],[1,-1]], b=[[0,1],[1,0]], x=[2,4];
  const bx=exactMap2(b,x), abx=exactMap2(a,bx.image.map(Number));
  const c=[[3,2],[-1,1]], cx=exactMap2(c,x);
  assert.deepEqual(abx.image,cx.image);
  assert.equal(Number(cx.determinant),Number(exactMap2(a,x).determinant)*Number(bx.determinant));
});
test('exact input domain, sparse rows, invalid rhs and immutability',()=>{
  for(const [a,b] of [[[],[]],[[[]],[0]],[[[1,2],[3]],[1,2]],[[[1]],[]],[[[1001]],[1]],[[[1.5]],[1]],[[[NaN]],[1]],[[[true]],[1]],[[Array(1)],[1]],[[[1]],Array(1)]]) assert.throws(()=>exactLinearSystem(a,b),RangeError);
  const a=[[1,2],[3,4]], b=[5,6]; exactLinearSystem(a,b);
  assert.deepEqual(a,[[1,2],[3,4]]);assert.deepEqual(b,[5,6]);
});
