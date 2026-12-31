import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {finiteRepresentation,finiteCharacterDecomposition} from '../js/algebra-number-theory/finite-characters.js';
import {finitePermutationGroup} from '../js/algebra-number-theory/finite-algebra.js';
const v=s=>s.split(','),ints=s=>v(s).map(Number),chunks=(a,n)=>Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));
const rep=s=>{const [d,x]=s.split(':');return chunks(chunks(chunks(ints(x),2),+d),+d)};
function cert(x,f){const [d,c,cc,k,fa,no,ir]=f.split('/');assert.equal(x.dimension,+d);assert.deepEqual(x.character.flat(),ints(c));assert.deepEqual(x.classCharacter.flat(),ints(cc));assert.deepEqual(x.kernel,ints(k));assert.equal(x.faithful,fa==='1');assert.equal(x.characterNorm,+no);assert.equal(x.irreducible,ir==='1');assert.ok(x.certificateValid);}
test('48 independent exact group character cases',()=>{
 for(let k=1;k<=4;k++)for(const line of readFileSync(new URL(`./finite-characters-${k}.tsv`,import.meta.url),'utf8').trim().split('\n')){
 const [name,n,e,t,inv,rs,tar,cl,cs,tc,gram,o,sd,complete,reg,rm,tm]=line.split('|'),T=chunks(ints(t),+n),iv=ints(inv),R=rs.split(';').map(rep),target=rep(tar),x=finiteCharacterDecomposition(T,+e,iv,R,target);
 assert.equal(x.order,+n);assert.deepEqual(x.conjugacyClasses,cl.split(';').map(ints));x.representations.forEach((r,i)=>cert(r,cs.split(';')[i]));cert(x.target,tc);assert.deepEqual(x.innerProducts.flat(2),v(gram));assert.equal(x.orthonormal,o==='1');assert.equal(x.sumSquaredDimensions,+sd);assert.equal(x.complete,complete==='1');assert.deepEqual(x.regularCharacter.flat(),ints(reg));assert.ok(x.certificateValid);
 if(rm==='-'){assert.equal(x.regularMultiplicities,null);assert.equal(x.regularReconstruction,null);assert.equal(x.targetMultiplicities,null);assert.equal(x.targetReconstruction,null);}
 else{assert.deepEqual(x.regularMultiplicities,ints(rm));assert.deepEqual(x.targetMultiplicities,ints(tm));assert.deepEqual(x.regularReconstruction,x.regularCharacter);assert.deepEqual(x.targetReconstruction,x.target.character);}
 }
});
test('inherited group API, arbitrary representation failure and malformed domain',()=>{
 const g=finitePermutationGroup(3,[[1,0,2],[1,2,0]]),R=g.elements.map(p=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[+(p[j]===i),0])));
 const x=finiteRepresentation(g.table,g.identity,g.inverses,R);assert.ok(x.faithful);assert.equal(x.characterNorm,2);assert.equal(x.irreducible,false);
 const t=[[0,1],[1,0]],iv=[0,1],r=[[[[1,0]]],[[[-1,0]]]];
 assert.throws(()=>finiteRepresentation(t,0,iv,[[[[1,0]]],[[[0,1]]]]),/product/);
 assert.throws(()=>finiteRepresentation(t,0,iv,[[[[0,0]]],[[[-1,0]]]]),/identity/);
 for(const q of [[],[[0,1],[0,0]],[[0,1],[1,2]],Array(2)])assert.throws(()=>finiteRepresentation(q,0,iv,r));
 for(const q of [[],[[[[1,0]]],[[[17,0]]]],[[[[1,0]]],[[[1.5,0]]]],[[[[1,0]]],[[[true,0]]]],Array(2),[[[[1,0]]],[[Array(2)]]]])assert.throws(()=>finiteRepresentation(t,0,iv,q));
 assert.throws(()=>finiteCharacterDecomposition(t,0,iv,[]));assert.throws(()=>finiteCharacterDecomposition(t,0,iv,Array(1)));
 const incomplete=finiteCharacterDecomposition(t,0,iv,[r]);assert.ok(incomplete.orthonormal&&!incomplete.complete&&incomplete.targetMultiplicities===null);
});
