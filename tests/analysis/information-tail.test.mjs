import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {finiteInformationMetrics,huffmanCodebookExact,huffmanEncodeExact,huffmanDecodeExact,bernoulliCgfReference,binomialTailRateReference} from '../../js/analysis/index.js';
const seq=s=>s.split(',').map(Number),fixture=n=>readFileSync(new URL('../fixtures/'+n,import.meta.url),'utf8').trim().split('\n');
function close(a,b,tol=5e-11){if(b===null)assert.equal(a,null);else assert.ok(Math.abs(a-b)<=Math.max(Number.MIN_VALUE,Math.abs(b)*tol),`${a} vs ${b}`);}
const numbers=a=>a.map(v=>v==='-'?null:Number(v));
test('independent high precision information metrics including tiny KL',()=>{
 const lines=fixture('finite-information.tsv');assert.equal(lines.length,76);
 for(const l of lines){const [p,q,h,c,d,s]=l.split('\t'),g=finiteInformationMetrics(seq(p),seq(q));[g.entropy,g.crossEntropy,g.klDivergence].forEach((x,i)=>close(x,numbers([h,c,d])[i],5e-12));assert.equal(g.supportMismatch,s==='1');}
});
test('exact deterministic Huffman tree and message round trip',()=>{
 const lines=fixture('huffman.tsv');assert.equal(lines.length,72);
 for(const l of lines){const [w,s,c,cost,total,avg,b]=l.split('\t'),W=seq(w),S=s==='-'?[]:seq(s),bits=b==='-'?'':b,codes=c.split(',').map(v=>v==='-'?null:v);
 assert.deepEqual(huffmanCodebookExact(W),{codes,weightedBits:Number(cost),totalWeight:Number(total),averageBits:seq(avg)});
 assert.equal(huffmanEncodeExact(W,S),bits);assert.deepEqual(huffmanDecodeExact(W,bits),S);}
});
test('stable tilted cumulants and exact binomial tail reference',()=>{
 const C=fixture('bernoulli-cgf.tsv'),T=fixture('binomial-tail.tsv');assert.equal(C.length,71);assert.equal(T.length,79);
 for(const l of C){const [p,t,...w]=l.split('\t'),g=bernoulliCgfReference(Number(p),Number(t)),a=numbers(w);Object.values(g).forEach((v,i)=>close(v,a[i]));}
 for(const l of T){const [n,k,p,...w]=l.split('\t'),g=binomialTailRateReference(Number(n),Number(k),Number(p)),a=numbers(w);Object.values(g).forEach((v,i)=>close(v,a[i]));}
});
test('support, code bounds and numeric domains',()=>{
 assert.equal(finiteInformationMetrics([1,2],[2,4]).klDivergence,0);
 assert.equal(finiteInformationMetrics([1,0],[0,1]).klDivergence,null);
 assert.ok(finiteInformationMetrics([1000000,999999],[999999,999998]).klDivergence>0);
 assert.deepEqual(huffmanCodebookExact([0,5]),{codes:[null,'0'],weightedBits:5,totalWeight:5,averageBits:[1,1]});
 for(const w of [[],[0],[true],[1.2],[-1],[1000001],Array(129).fill(1),Array(2)])assert.throws(()=>huffmanCodebookExact(w),RangeError);
 assert.throws(()=>finiteInformationMetrics([1],[1,1]),RangeError);
 for(const s of [[0],[2],[false],[0.5],Array(1),Array(4097).fill(1)])assert.throws(()=>huffmanEncodeExact([0,1],s),RangeError);
 for(const b of ['1','x','0'.repeat(4097),'0'.repeat(65537)])assert.throws(()=>huffmanDecodeExact([0,1],b),RangeError);
 assert.throws(()=>huffmanDecodeExact([1,1,1],'1'),RangeError);
 const fib=[1,1];while(fib.at(-1)+fib.at(-2)<=1e6)fib.push(fib.at(-1)+fib.at(-2));assert.throws(()=>huffmanEncodeExact(fib,Array(4096).fill(0)),RangeError);
 for(const [p,t] of [[-1,0],[1000001,0],[true,0],[1,1001],[1,NaN],[1,true]])assert.throws(()=>bernoulliCgfReference(p,t),RangeError);
 for(const [n,k,p] of [[0,0,1],[4097,1,1],[1,-1,1],[1,3,1],[1,1,-1],[1,1,1000001],[1,1,true],[1,0.5,1]])assert.throws(()=>binomialTailRateReference(n,k,p),RangeError);
 assert.ok(binomialTailRateReference(4096,4096,1).logTail<-50000);
});
