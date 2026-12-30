import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {finiteBayesExact,betaBinomialExact,exactSpdConditioningSolve,exactFeatureGaussian} from '../../js/analysis/index.js';
const seq=s=>s.split(',').map(Number),mat=s=>s.split(';').map(seq),flat=x=>x===null?'-':Array.isArray(x)?x.map(flat).join(','):String(x);
const fixture=n=>readFileSync(new URL('../fixtures/'+n,import.meta.url),'utf8').trim().split('\n');
function same(g,w){assert.deepEqual(Object.values(g).map(flat),w);}
test('finite Bayes and beta-binomial independent exact reference',()=>{
  const A=fixture('finite-bayes.tsv'),B=fixture('beta-binomial.tsv');assert.equal(A.length,66);assert.equal(B.length,72);
  for(const l of A){const [p,q,...w]=l.split('\t');const g=finiteBayesExact(seq(p),seq(q));same(g,w);assert.equal(g.prior.length,seq(p).length);}
  for(const l of B){const [p,...w]=l.split('\t');const a=seq(p),g=betaBinomialExact(...a);same(g,w);assert.equal(g.predictive.length,a[4]+1);}
});
test('exact SPD factors, residual and feature-space Gaussian conditional',()=>{
  const S=fixture('spd-conditioning.tsv'),G=fixture('feature-gp.tsv');assert.equal(S.length,59);assert.equal(G.length,60);
  for(const l of S){const [a,b,...w]=l.split('\t');const H=mat(a),g=exactSpdConditioningSolve(H,seq(b));same(g,w);assert.equal(g.L.length,H.length);assert.ok(g.residual.every(v=>v[0]===0));}
  for(const l of G){const [x,u,y,n,...w]=l.split('\t');const X=mat(x),U=mat(u),g=exactFeatureGaussian(X,U,seq(y),Number(n));same(g,w);assert.equal(g.posteriorCovariance.length,U.length);assert.ok(g.posteriorCovariance.every(r=>r.length===U.length));assert.equal(g.linearWeights.length,X[0].length);}
});
test('explicit evidence, SPD and arithmetic guards',()=>{
  assert.deepEqual(finiteBayesExact([1,0],[0,10000]),{evidence:[0,1],prior:[[1,1],[0,1]],posterior:null});
  assert.deepEqual(betaBinomialExact(1,1,1,1,2),{posterior:[2,1],countEvidence:[1,2],mean:[2,3],variance:[1,18],predictive:[[1,6],[1,3],[1,2]]});
  const g=exactFeatureGaussian([[1]],[[1],[0],[-1]],[2],1);assert.deepEqual(g.posteriorMean,[[1,1],[0,1],[-1,1]]);assert.deepEqual(g.posteriorCovariance,[[[1,2],[0,1],[-1,2]],[[0,1],[0,1],[0,1]],[[-1,2],[0,1],[1,2]]]);
  for(const [p,l] of [[[],[]],[[0],[1]],[[1],[1,2]],[[1],[10001]],[[true],[1]],[[1],[false]],[[1.5],[1]],[Array(129).fill(1),Array(129).fill(1)]])assert.throws(()=>finiteBayesExact(p,l),RangeError);
  for(const a of [[0,1,1,1,1],[1,17,1,1,1],[1,1,17,1,1],[1,1,1,2,1],[1,1,1,1,17],[true,1,1,1,1]])assert.throws(()=>betaBinomialExact(...a),RangeError);
  for(const H of [[],[[0]],[[1,1],[1,1]],[[1,2],[2,1]],[[1,2],[3,1]],[[4097]],[[true]],[[1,2],[3]]])assert.throws(()=>exactSpdConditioningSolve(H,Array(H.length).fill(1)),RangeError);
  const large=[[4001,7,11,13,17,19],[7,4013,23,29,31,37],[11,23,4021,41,43,47],[13,29,41,4027,53,59],[17,31,43,53,4049,61],[19,37,47,59,61,4051]];
  assert.throws(()=>exactSpdConditioningSolve(large,Array(6).fill(1)),/reduced rational/);
  for(const [x,u,y,n] of [[[],[[1]],[1],1],[[[1]],[[]],[1],1],[[[1]],[[1]],[1],0],[[[1]],[[1]],[1],65],[[[9]],[[1]],[1],1],[[[1]],[[true]],[1],1],[[[1]],[[1]],[65],1],[[[1]],[[1]],[],1],[[[1,2,3,4,5]],[[1]],[1],1]])assert.throws(()=>exactFeatureGaussian(x,u,y,n),RangeError);
});
