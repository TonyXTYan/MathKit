import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {polynomialDivision as D,buchbergerCertificate as B,quadraticExtension as Q} from '../../js/algebra/index.js';
const csv=a=>a.join(','),ps=a=>a.length?a.map(csv).join(';'):'-',pss=a=>a.map(ps).join('~');
const pc=c=>[csv(c.pair),ps(c.sPolynomial),pss(c.quotients),ps(c.remainder),String(c.steps)].join(':');
const cs=c=>c.length?c.map(v=>pc(v)+':'+v.scaleFactor+':'+v.addedIndex).join('/'):'!',pcs=c=>c.length?c.map(pc).join('/'):'!';
const rd=r=>[ps(r.normalizedDividend),pss(r.normalizedDivisors),pss(r.quotients),ps(r.remainder),String(r.steps)];
const rb=r=>[pss(r.normalizedGenerators),csv(r.initialScales),pss(r.basis),cs(r.construction),pcs(r.pairs),ps(r.normalizedTarget),pss(r.targetQuotients),ps(r.targetRemainder),String(r.targetSteps),String(Number(r.member))];
const rq=r=>[...['modulus','left','right','sum','product','leftConjugate','rightConjugate','leftFrobenius','rightFrobenius','traces','norms'].map(k=>csv(r[k])),...['leftInverse','rightInverse'].map(k=>r[k]===null?'null':csv(r[k]))];
const ints=s=>s.split(',').map(Number),inp=s=>s==='-'?[]:s.split(';').map(ints),inps=s=>s.split('~').map(inp);
test('120 exact independent SymPy cases',()=>{const lines=readFileSync(new URL('../fixtures/finite-polynomial.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,120);
 for(const line of lines){const f=line.split('|'),p=Number(f[1]);if(f[0]==='D')assert.deepEqual(rd(D(p,inp(f[2]),inps(f[3]))),f.slice(4));else if(f[0]==='B')assert.deepEqual(rb(B(p,inps(f[2]),inp(f[3]))),f.slice(4));else assert.deepEqual(rq(Q(p,ints(f[2]),ints(f[3]),ints(f[4]))),f.slice(5));}
});
const degreeCap=[[[3,1,1],[1,1,4],[4,1,2],[1,4,1],[4,0,2],[3,2,1]],[[1,4,2],[2,2,1],[1,0,2],[1,5,4],[2,4,3],[0,3,2]],[[6,0,4],[4,2,2],[1,5,2],[0,5,1],[0,2,1],[0,4,2]]];
const basisCap=[[[2,1,3],[0,1,2],[0,0,2],[2,2,2]],[[2,2,5],[0,1,1],[2,1,5],[4,0,4]],[[0,0,2],[4,0,5],[0,1,5],[0,3,1]]];
test('shape, prime, degree and basis caps, reducible zero-divisor guards',()=>{
 for(const p of [1,4,33,true,3.5])assert.throws(()=>D(p,[],[[[0,0,1]]]),RangeError);
 for(const f of [[[6,1,1]],[[0,0,3]],[[0,0,true]],[[0,0,NaN]],[[0,0]],Array(33).fill([0,0,1])])assert.throws(()=>D(3,f,[[[0,0,1]]]),RangeError);
 assert.throws(()=>D(3,[],[[]]),RangeError);assert.throws(()=>D(3,[],[[[1,1,1],[1,1,-1]]]),RangeError);
 assert.throws(()=>B(3,[[]],[]),RangeError);assert.throws(()=>B(5,degreeCap,[]),/resource cap: total degree/);assert.throws(()=>B(7,basisCap,[]),/resource cap: basis size/);
 assert.throws(()=>Q(2,[0,1],[0,0],[0,1]),/reducible/);assert.throws(()=>Q(3,[0,0],[0,0],[0,0]),/reducible/);assert.throws(()=>Q(2,[1,1],[true,0],[0,1]),RangeError);
 assert.deepEqual(Q(2,[1,1],[0,1],[0,1]).product,[1,1]);assert.equal(Q(2,[1,1],[0,0],[0,1]).leftInverse,null);
 assert.equal(B(3,[[[1,0,1]],[[0,1,1]]],[[0,0,1]]).member,false);
});
