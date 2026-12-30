import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {permutationCompose,permutationInverse,finitePermutationGroup,finitePermutationSubgroup,exactGcd,
 modularArithmetic,finiteModularRing,checkFiniteGroupTable} from '../../js/algebra-number-theory/index.js';
const vals=s=>s===''?[]:s.split(',').map(Number),csv=a=>a.map(x=>x===null?'-':x).join(',');
const mat=a=>a.map(csv).join(':'),truth=x=>x?'1':'0';
const groupArgs=s=>{const [n,g]=s.split(';');return [Number(n),g===''?[]:g.split(':').map(vals)];};
test('finite algebra matches independent SymPy fixtures',()=>{
  const rows=readFileSync(new URL('../finite-algebra.tsv',import.meta.url),'utf8').trimEnd().split('\n');
  for(const line of rows){
    const [k,a,b,want]=line.split('\t');let got;
    if(k==='group'){
      const g=finitePermutationGroup(...groupArgs(a));
      assert.equal(checkFiniteGroupTable(g.table,g.identity,g.inverses),true);
      got=[mat(g.elements),mat(g.table),csv(g.inverses),mat(g.orbits),mat(g.conjugacyClasses),truth(g.abelian)].join('~');
    }else if(k==='subgroup'){
      const h=finitePermutationSubgroup(...groupArgs(a),vals(b));
      got=[truth(h.isSubgroup),truth(h.normal),mat(h.leftCosets),mat(h.rightCosets),h.quotientTable===null?'-':mat(h.quotientTable)].join('~');
    }else if(k==='compose')got=csv(permutationCompose(vals(a),vals(b)));
    else if(k==='inverse')got=csv(permutationInverse(vals(a)));
    else if(k==='ring'){
      const r=finiteModularRing(Number(a));
      got=[mat(r.add),mat(r.multiply),csv(r.inverses),csv(r.units),truth(r.field)].join('~');
    }else if(k==='ring-summary'){
      const r=finiteModularRing(Number(a));got=[csv(r.inverses),csv(r.units),truth(r.field)].join('~');
      for(let z=0;z<r.modulus;z++)assert.equal(r.inverses[z]!==null,exactGcd(z,r.modulus)===1);
    }else if(k==='mod'){
      const r=modularArithmetic(...vals(a));got=csv([r.a,r.b,r.sum,r.product,r.negative,r.gcd,r.inverse]);
    }else if(k==='gcd')got=String(exactGcd(...vals(a)));
    else throw Error(k);
    assert.equal(got,want,k+' '+a+' '+b);
  }
});
test('malformed inputs and exact rejection of well-shaped invalid operation tables',()=>{
  for(const f of [
    ()=>permutationCompose([0,0],[0,1]),()=>permutationInverse([0,,2]),()=>permutationInverse([1,0,2,3,4,5]),
    ()=>finitePermutationGroup(3,[,[0,1,2]]),()=>finitePermutationGroup(2,Array(13).fill([0,1])),
    ()=>finitePermutationSubgroup(2,[[1,0]],[0,0]),()=>finitePermutationSubgroup(2,[[1,0]],[2]),
    ()=>exactGcd(Infinity,1),()=>modularArithmetic(1,0,0),()=>modularArithmetic(5,1.2,1),
    ()=>finiteModularRing(65),()=>checkFiniteGroupTable([[0,1],[1,2]],0,[0,1]),
    ()=>checkFiniteGroupTable([[0,1],[1,0]],0,[0,,]),()=>checkFiniteGroupTable([[0,1],[,0]],0,[0,1])
  ])assert.throws(f,RangeError);
  assert.equal(checkFiniteGroupTable([[0,1],[1,0]],0,[0,1]),true);
  assert.equal(checkFiniteGroupTable([[0,1],[1,1]],0,[0,1]),false);
  assert.equal(checkFiniteGroupTable([[0,1],[1,0]],1,[0,1]),false);
  // Identity and inverse all pass, but associativity fails (loop, not group).
  const bad=[[0,1,2],[1,0,1],[2,2,0]];
  assert.equal(checkFiniteGroupTable(bad,0,[0,1,2]),false);
});
test('quotient representative independence for normal A3 subgroup and noncommuting S3',()=>{
  const gs=[[1,2,0],[1,0,2]],g=finitePermutationGroup(3,gs);
  const H=finitePermutationSubgroup(3,gs,[0,1]); // incomplete cyclic subgroup
  assert.equal(g.abelian,false);
  const even=g.elements.map((p,i)=>[p,i]).filter(([p])=>{
    let n=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)if(p[i]>p[j])n++;
    return n%2===0;
  }).map(([,i])=>i);
  const A=finitePermutationSubgroup(3,gs,even);assert.equal(A.normal,true);
  assert.deepEqual(A.quotientTable,[[0,1],[1,0]]);
  const index=new Map(A.leftCosets.flatMap((c,i)=>c.map(x=>[x,i])));
  for(const [i,c] of A.leftCosets.entries())for(const [j,d] of A.leftCosets.entries())
    for(const x of c)for(const y of d)assert.equal(index.get(g.table[x][y]),A.quotientTable[i][j]);
  assert.equal(H.isSubgroup,false);
});
