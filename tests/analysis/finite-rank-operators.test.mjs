import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {finiteRankOperator} from '../../js/analysis/finite-rank-operators.js';
const ints=s=>s.split(',').map(Number);
const q=s=>s.split('/');
const fields=['weights','inputNormSquared','testNormSquared','action','adjointAction','retainedAction','residualAction','pairing','adjointPairing','selfAdjointMismatch','retainedSelfAdjoint','hilbertSchmidtSquared','retainedHilbertSchmidtSquared','residualHilbertSchmidtSquared','actionNormSquared','residualActionNormSquared','actionBoundSquared','residualBoundSquared','actionBoundSlack','residualBoundSlack','rowCauchySlacks','residualRowCauchySlacks','truncationResidualHilbertSchmidtSquared'];
const vectors=new Set([0,3,4,5,6,20,21,22]);
test('96 independent exact operator polynomial integrations',()=>{
 for(let k=1;k<=3;k++)for(const line of readFileSync(new URL(`../finite-rank-operators-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const [nn,mm,cs,fs,gs,...expected]=line.split('|'),n=+nn,m=+mm,a=ints(cs),C=Array.from({length:n},(_,i)=>a.slice(i*n,(i+1)*n)),r=finiteRankOperator(C,ints(fs),ints(gs),m);
 fields.forEach((field,j)=>assert.deepEqual(r[field],vectors.has(j)?expected[j].split(',').map(q):j===9?(expected[j]==='-'?null:ints(expected[j])):j===10?expected[j]==='-':q(expected[j])));
 assert.equal(r.selfAdjoint,expected[9]==='-');assert.equal(r.dimension,n);assert.equal(r.retained,m);assert.equal(r.basis,'shifted-legendre-L2-0-1');assert.equal(r.certificateValid,true);
 }
});
test('Domain, sparse holes and extreme exact bounds',()=>{
 for(const args of [[[],[],[],0],[[[1,2]],[1],[1],0],[[[1]],[1,2],[1],1],[[[1001]],[1],[1],1],[[[1]],[true],[1],0],[[[1]],[1],[1],2],[[[1]],[1],[1],.5],[Array(1),[1],[1],0],[[Array(1)],[1],[1],0],[[[1]],Array(1),[1],0]])assert.throws(()=>finiteRankOperator(...args));
 const n=8,C=Array.from({length:n},()=>Array(n).fill(1000)),f=Array(n).fill(1000);
 const r=finiteRankOperator(C,f,f,8);assert.deepEqual(r.actionBoundSlack,['0','1']);assert.deepEqual(r.residualBoundSquared,['0','1']);assert.equal(r.selfAdjoint,true);
});
