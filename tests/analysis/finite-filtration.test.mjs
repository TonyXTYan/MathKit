import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {finiteConditionalMeanExact,finiteFiltrationCertificate,exponentialDistributionReference,exponentialQuantileReference,geometricDistributionReference} from '../../js/analysis/index.js';
const seq=s=>s.split(',').map(Number),mat=s=>s.split(';').map(seq),pairs=v=>Array.from({length:v.length/2},(_,i)=>v.slice(i*2,i*2+2));
const fixture=name=>readFileSync(new URL('../fixtures/'+name,import.meta.url),'utf8').trim().split('\n');
test('finite filtration, exact conditional means and stopped martingales',()=>{
  const lines=fixture('finite-filtration.tsv');assert.equal(lines.length,70);
  for(const line of lines){
    const [w,p,x,t,f,m,y,e]=line.split('\t'),W=seq(w),P=mat(p),X=mat(x),T=seq(t),F=seq(f).map(Boolean),M=m==='-'?[]:mat(m).map(pairs),Y=mat(y),E=pairs(seq(e));
    assert.deepEqual(finiteFiltrationCertificate(W,P,X,T),{refining:F[0],adapted:F[1],martingale:F[2],stoppingTime:F[3],nextMeans:M,stopped:Y,stoppedAdapted:F[4],stoppedMartingale:F[5],initialExpectation:E[0],terminalExpectation:E[1],stoppedExpectation:E[2]});
    if(P.length>1)assert.deepEqual(finiteConditionalMeanExact(W,X[1],P[0]),M[0]);
  }
});
function close(a,b,log=false){if(b===null)assert.equal(a,null);else assert.ok(Math.abs(a-b)<=Math.max(log?1e-13:Number.MIN_VALUE,Math.abs(b)*5e-12),`${a} vs ${b}`);}
test('350-digit standard distribution reference fixtures',()=>{
  const lines=fixture('standard-distributions.tsv');assert.equal(lines.length,136);
  for(const line of lines){
    const [k,a,b,...y]=line.split('\t'),want=y.map(x=>x==='-'?null:Number(x));
    const got=k==='Q'?[exponentialQuantileReference(Number(a),Number(b))]:Object.values(k==='E'?exponentialDistributionReference(Number(a),Number(b)):geometricDistributionReference(Number(a),Number(b)));
    got.forEach((v,i)=>close(v,want[i],k!=='Q'&&(i===3||i===4)));
  }
});
test('domain guards and one-step certificates',()=>{
  const w=[1,1],P=[[0,0],[0,1]],X=[[0,0],[-1,1]];
  assert.deepEqual(finiteConditionalMeanExact([1,2],[1,0],[0,0]),[[1,3],[1,3]]);
  const c=finiteFiltrationCertificate(w,P,X,[1,1]);assert.ok(c.martingale&&c.stoppingTime&&c.stoppedMartingale);
  assert.deepEqual(c.stoppedExpectation,[0,1]);
  assert.equal(finiteFiltrationCertificate(w,P,X,[0,1]).stoppingTime,false);
  for(const W of [[],[0,1],[-1,1],[1,true],[1,1.2],[1,1e6+1],Array(129).fill(1),Array(2)])assert.throws(()=>finiteFiltrationCertificate(W,P,X,[1,1]),RangeError);
  for(const PP of [[],[[0,0],[0,2]],[[0,0],[0,true]],[[0,0],Array(2)],Array(33).fill([0,0])])assert.throws(()=>finiteFiltrationCertificate(w,PP,X,[1,1]),RangeError);
  for(const XX of [[[0,0],[0,1.2]],[[0,0],[0,1e6+1]],[[0,0],[1]],[[0,0],[0,true]]])assert.throws(()=>finiteFiltrationCertificate(w,P,XX,[1,1]),RangeError);
  for(const t of [[0,2],[1,-1],[false,1],[0,0.5]])assert.throws(()=>finiteFiltrationCertificate(w,P,X,t),RangeError);
  for(const r of [0,-1,1e-110,1e101,Infinity,NaN,true])assert.throws(()=>exponentialDistributionReference(r,0),RangeError);
  for(const x of [1e-110,1e101,Infinity,true])assert.throws(()=>exponentialDistributionReference(1,x),RangeError);
  for(const u of [-1,1,1.1,1e-110,true])assert.throws(()=>exponentialQuantileReference(1,u),RangeError);
  for(const p of [0,1.1,1e-110,true])assert.throws(()=>geometricDistributionReference(p,0),RangeError);
  for(const k of [-1,1e6+1,0.5,true])assert.throws(()=>geometricDistributionReference(.5,k),RangeError);
  assert.equal(exponentialDistributionReference(1e100,8e-98).survival,0);
  assert.ok(exponentialDistributionReference(1e100,8e-98).pdf>0);
  assert.ok(geometricDistributionReference(1e-100,0).cdf>0);
});
