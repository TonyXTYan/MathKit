import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {tiledMatmul,deterministicReduction,deterministicScan} from '@tonyxtyan/mathkit/linear-algebra';
const vec=s=>s.split(',').map(Number);
const rows=Array.from({length:7},(_,i)=>readFileSync(new URL('../fixtures-tiled-matrix-'+(i+1)+'.txt',import.meta.url),'utf8').trim().split('\n')).flat();
function close(x,y){assert.ok(Math.abs(x-y)<=2e-13*Math.max(1e-300,Math.abs(y)),`${x} != ${y}`);}
test('independent exact matrix and scan fixtures',()=>{
 for(const row of rows){const[k,a,b,c,d]=row.split('|');
  if(k==='M'){const [m,kk,n,t]=vec(a),A=vec(b),B=vec(c),r=tiledMatmul(A,B,m,kk,n,t),want=vec(d);
   assert.equal(r.products,m*kk*n);r.values.forEach((v,i)=>close(v,want[i]));for(const tile of [1,3,7,32,64]){const s=tiledMatmul(A,B,m,kk,n,tile);assert.deepEqual(s.values,r.values);assert.equal(s.recovered,r.recovered);}
  }else if(k==='R'){const r=deterministicReduction(vec(a)),v=vec(b);assert.equal(r.sequential,v[0]);assert.equal(r.tree,v[1]);close(r.accurate,v[2]);assert.equal(r.treeAdds,+c);}
  else{const r=deterministicScan(vec(a)),tr=vec(b),ex=vec(c);assert.deepEqual(r.tree,tr);r.accurate.forEach((v,i)=>close(v,ex[i]));assert.equal(r.treeAdds,+d);}
 }
});
test('range, cancellation and association semantics',()=>{
 const r=tiledMatmul([2**450,1,-(2**450)],[2**450,1,2**450],1,3,1);assert.deepEqual(r.values,[1]);assert.equal(r.recovered,1);
 const a=[1e100,1,-1e100,1],red=deterministicReduction(a),scan=deterministicScan(a);assert.equal(red.tree,0);assert.equal(scan.tree.at(-1),1);assert.equal(red.accurate,2);assert.equal(scan.accurate.at(-1),2);
 assert.equal(tiledMatmul([2**-450],[2**-450],1,1,1).values[0],2**-900);
 for(const f of [()=>tiledMatmul([1],[1],0,1,1),()=>tiledMatmul([1],[1],1,1,1,65),()=>tiledMatmul([1],[1],1,2,1),()=>tiledMatmul([NaN],[1],1,1,1),()=>tiledMatmul([2**-451],[1],1,1,1),()=>tiledMatmul([2**451],[1],1,1,1),()=>deterministicScan([]),()=>deterministicReduction([Infinity])])assert.throws(f);
});
