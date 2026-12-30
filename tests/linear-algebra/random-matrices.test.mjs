import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync,readdirSync} from 'node:fs';
import {ensembleNormals,ensembleSpectrum,ensembleMatrix,spectralHistogram} from '../../js/linear-algebra/index.js';
const arr=s=>s.split(',').map(Number);
const close=(a,b,scale)=>assert.ok(Math.abs(a-b)<=2e-12*scale+Number.MIN_VALUE,`${a} vs ${b}, scale ${scale}`);
test('finite ensemble spectra against independent NumPy',()=>{
  const files=readdirSync(new URL('../fixtures/',import.meta.url)).filter(s=>s.startsWith('random-matrices-'));
  for(const f of files)for(const line of readFileSync(new URL('../fixtures/'+f,import.meta.url),'utf8').trim().split('\n')){
    const [k,ns,ms,zs,es,vs,m1,m2,cs,b,a,sc]=line.split('|'),n=+ns,m=+ms,s=+sc,c=k==='goe'?n*(n+1)/2:k==='gue'?n*n:n*m;
    const z=zs.startsWith('seed:')?ensembleNormals(k,n,m,123456789):['zero','ones','mod3'].includes(zs)?Array.from({length:c},(_,i)=>zs==='zero'?0:zs==='ones'?1:i%3-1):arr(zs);
    const got=ensembleSpectrum(k,n,m,z,arr(es));got.values.forEach((x,i)=>close(x,arr(vs)[i],s));close(got.moment1,+m1,s);close(got.moment2,+m2,Math.max(s*s,1e-300));assert.deepEqual(got.counts,arr(cs));assert.equal(got.below,+b);assert.equal(got.above,+a);assert.ok(got.spacings.every(x=>x>=0));
  }
});
test('ensemble domain, exact histogram boundaries and seeded replay',()=>{
  assert.deepEqual(spectralHistogram([-2,-1,0,1,2],[-1,0,1]),{counts:[1,2],below:1,above:1});
  assert.throws(()=>spectralHistogram([2**53],[2**53,2**53+1]));
  assert.deepEqual(spectralHistogram([2**53+1],[2**53-1,2**53]),{counts:[1],below:0,above:0});
  assert.deepEqual(spectralHistogram([-(2**53)-1],[-(2**53),-(2**53)+1]),{counts:[1],below:0,above:0});
  assert.deepEqual(ensembleNormals('gue',3,3,42),ensembleNormals('gue',3,3,42));
  assert.notDeepEqual(ensembleNormals('gue',3,3,42),ensembleNormals('gue',3,3,43));
  for(const args of [['goe',1,2,[0]],['goe',17,17,[]],['gue',2,2,[0,0,0]],['goe',1,1,[1e-71]],['goe',1,1,[true]],['goe',1,1,[Infinity]],['goe',1,1,Array(1)]])assert.throws(()=>ensembleMatrix(...args));
  for(const edges of [[0,0],[0,NaN],[1,0]])assert.throws(()=>spectralHistogram([],edges));
  assert.throws(()=>ensembleNormals('goe',1,1,-1));
  assert.ok(ensembleSpectrum('wishart',1,1,[1e-70],[-1,1]).moment2>0);
});
