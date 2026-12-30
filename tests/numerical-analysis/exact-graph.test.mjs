import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {exactGraphForward,exactGraphReverse,exactGraphIntervals,exactGraphRootBracket,exactGraphIntegralBounds} from '../../js/numerical-analysis/index.js';
const list=s=>s.split(',').map(Number);
const rows=(v,n)=>Array.from({length:v.length/n},(_,i)=>v.slice(i*n,(i+1)*n));
test('exact graph matches independent symbolic values, gradients, adjoints and boxes',()=>{
  const data=readFileSync(new URL('../fixtures/exact-graph.tsv',import.meta.url),'utf8').trim().split('\n');
  assert.equal(data.length,100);
  for(const line of data){
    const [g,x,b,v,d,a,r]=line.split('\t'),nodes=g.split(';').map(list),inputs=list(x),values=list(v),gradients=rows(list(d),inputs.length),intervals=rows(list(r),2);
    assert.deepEqual(exactGraphForward(nodes,inputs),{values,gradients,value:values.at(-1),gradient:gradients.at(-1)});
    assert.deepEqual(exactGraphReverse(nodes,inputs),{values,adjoints:list(a),value:values.at(-1),gradient:gradients.at(-1)});
    assert.deepEqual(exactGraphIntervals(nodes,rows(list(b),2)),{intervals,interval:intervals.at(-1)});
  }
});
test('polynomial bracket and rectangle certificate',()=>{
  const g=[[1,0,0],[4,0,0],[0,2,0],[3,1,2]];
  assert.deepEqual(exactGraphRootBracket(g,1,2),{endpointValues:[-1,2],bracket:true,excluded:false,interval:[-1,2]});
  assert.deepEqual(exactGraphRootBracket(g,2,3),{endpointValues:[2,7],bracket:false,excluded:true,interval:[2,7]});
  assert.deepEqual(exactGraphRootBracket(g,-2,2),{endpointValues:[2,2],bracket:false,excluded:false,interval:[-6,2]});
  assert.deepEqual(exactGraphIntegralBounds(g,[0,1,2]),[-3,1]);
  const q=[[1,0,0],[3,0,0]];
  assert.deepEqual(exactGraphRootBracket(q,0,0),{endpointValues:[0,0],bracket:true,excluded:false,interval:[0,0]});
});
test('shape, range, overflow and sparse-array guards',()=>{
  const M=Number.MAX_SAFE_INTEGER;
  const bad=[[],[[2,0,0]],[[1,1,0]],[[0,1,1]],[[5,0,0]],[[0,0,0],[5,0,1]],[[6,0,0]],[[0,0,0.5]],[[0,true,0]],[[0,M+1,0]],Array(1),[[0,1]],[[0,0,0],[2,-1,0]],Array.from({length:129},()=>[0,0,0])];
  for(const g of bad){for(const f of [exactGraphForward,exactGraphReverse])assert.throws(()=>f(g,[1]),RangeError);assert.throws(()=>exactGraphIntervals(g,[[0,1]]),RangeError);}
  for(const x of [[],[true],[1.2],Array(1),[Infinity],Array(17).fill(0)])assert.throws(()=>exactGraphForward([[0,1,0]],x),RangeError);
  for(const b of [[[2,1]],[[0,true]],[[0,M+1]],Array(1)])assert.throws(()=>exactGraphIntervals([[1,0,0]],b),RangeError);
  const overflow=[[0,M,0],[0,1,0],[2,0,1]];
  for(const f of [exactGraphForward,exactGraphReverse])assert.throws(()=>f(overflow,[0]),RangeError);
  assert.throws(()=>exactGraphIntervals(overflow,[[0,1]]),RangeError);
  const derivativeOverflow=[[1,0,0],[0,M,0],[4,0,1],[2,2,2]];
  assert.throws(()=>exactGraphForward(derivativeOverflow,[0]),RangeError);
  assert.throws(()=>exactGraphReverse(derivativeOverflow,[0]),RangeError);
  assert.throws(()=>exactGraphIntervals([[1,0,0],[4,0,0]],[[-M,M]]),RangeError);
  assert.throws(()=>exactGraphIntegralBounds([[0,1,0]],[0,0]),RangeError);
  assert.throws(()=>exactGraphIntegralBounds([[0,1,0]],[-M,M]),RangeError);
});
