import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {planarPoissonBracket,canonicalShearOrbit,harmonicStepCertificate} from '../../js/dynamical-systems/index.js';
import {velocityVerletStep} from '../../js/numerical-analysis/index.js';
const ints=s=>s==='-'?[]:s.split(',').map(Number);
const rows=(s,n)=>{const a=ints(s);return Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));};
test('exact Hamiltonian fixtures and existing Verlet reference',()=>{
 const lines=readFileSync(new URL('../fixtures/hamiltonian-maps.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,210);
 for(const line of lines){const [type,a,b,c]=line.split('|');
  if(type==='B')assert.deepEqual(planarPoissonBracket(rows(a,3),rows(b,3)),rows(c,3));
  else if(type==='R')assert.throws(()=>canonicalShearOrbit(...ints(a)),RangeError);
  else if(type==='S'){const r=canonicalShearOrbit(...ints(a));assert.deepEqual(r.rows,rows(b,8));if(c==='-')assert.equal(r.finiteTimeLogStretch,null);else assert.ok(Math.abs(r.finiteTimeLogStretch-Number(c))<1e-12);}
  else if(type==='H'){const r=harmonicStepCertificate(...ints(a));assert.deepEqual(r.verlet,rows(b,6));assert.deepEqual(r.euler,rows(c,6));
   let [q,p,n]=ints(a);for(let i=1;i<=n;i++){const next=velocityVerletStep(x=>x,x=>[-x[0]],[q],[p],.5);q=next.q[0];p=next.p[0];const row=r.verlet[i];assert.equal(q,row[0]/row[2]);assert.equal(p,row[1]/row[2]);}
  }else assert.fail(type);
 }
});
test('guards and deterministic inverses',()=>{
 for(const t of [[1,0,0,9],[5,0,0,1],[0,0,3,1],[true,0,1,1],[0,0,0,1.5],[NaN,0,0,0],[1,1,2,8]])assert.throws(()=>canonicalShearOrbit(...t));
 for(const t of [[0,0,5],[0,0,-1],[4,4,1.5],[0,0,Infinity]])assert.throws(()=>harmonicStepCertificate(...t));
 for(const f of [[[5,0,1]],[[3,2,1]],[[1,1,17]],[[1,1,true]],[Array(3)],'bad',Array(16).fill([0,0,1])])assert.throws(()=>planarPoissonBracket(f,[]));
 assert.deepEqual(planarPoissonBracket([[1,0,1],[1,0,-1]],[[0,1,1]]),[]);
 const r=canonicalShearOrbit(0,0,0,8);assert.deepEqual(r.rows.at(-1),[0,0,1,8,0,1,66,1]);assert.ok(r.finiteTimeLogStretch>0);
});
