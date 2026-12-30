import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {grassmannAlgebra as G,koszulComplex as K,koszulChainComposition as M} from '../../js/algebra/index.js';
const csv=a=>a.join(','),mat=a=>a.length?a.map(csv).join(';'):'-',grades=a=>a.map(csv).join('/'),cols=a=>a.map(g=>g.map(mat).join('~')).join('/');
const rg=r=>['product','gradedSwapped','gradedCommutator','dLeft','dRight','dProduct','leibnizRhs','dSquaredLeft','dSquaredRight','berezin'].map(k=>csv(r[k]));
const rk=r=>[grades(r.grades),csv(r.dimensions),cols(r.differential),csv(r.ranks),csv(r.betti),String(Number(r.exact)),String(r.euler),String(r.pivot),String(r.homotopyScale),r.homotopyNumerators===null?'null':cols(r.homotopyNumerators)];
const rm=r=>[...['firstBladeMap','secondBladeMap','compositeGenerators','compositeBladeMap','sequentialBladeMap'].map(k=>mat(r[k])),String(Number(r.commuting))];
const ints=s=>s.split(',').map(Number),pairs=s=>s.split(';').map(ints);
test('120 exact independently derived fixtures',()=>{
 const lines=readFileSync(new URL('../fixtures/grassmann-koszul.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,120);
 for(const line of lines){const f=line.split('|');if(f[0]==='G')assert.deepEqual(rg(G(ints(f[1]),ints(f[2]),ints(f[3]))),f.slice(4));else if(f[0]==='K')assert.deepEqual(rk(K(ints(f[1]))),f.slice(2));else assert.deepEqual(rm(M(ints(f[1]),ints(f[2]),ints(f[3]),pairs(f[4]),pairs(f[5]))),f.slice(6));}
});
test('bounds, nilpotence, signed homotopy, composition',()=>{
 for(const v of [[],[0,0,0,0,0],[17],[true],[NaN],[1.5]])assert.throws(()=>K(v),RangeError);
 assert.throws(()=>G([1],[0],[0,0]),RangeError);assert.throws(()=>G([1],[0,true],[0,0]),RangeError);assert.throws(()=>G([1],[0,17],[0,0]),RangeError);
 assert.throws(()=>M([1],[0],[0],[[0,1]],[[0,1]]),RangeError);assert.throws(()=>M([0],[0],[0],[[1,1]],[[0,1]]),RangeError);
 assert.throws(()=>M([0],[0],[0],[[0,5]],[[0,1]]),RangeError);assert.throws(()=>M([0],[0],[0],[[0,true]],[[0,1]]),RangeError);
 assert.deepEqual(G([1,2],[0,1,0,0],[0,1,0,0]).product,[0,0,0,0]);
 assert.deepEqual(G([1,2],[0,1,0,0],[0,0,1,0]).product,[0,0,0,1]);
 assert.deepEqual(K([0,0]).betti,[1,2,1]);assert.deepEqual(K([0,-2]).betti,[0,0,0]);assert.equal(K([0,-2]).homotopyScale,-2);
 assert.deepEqual(M([0,0],[0,0],[0,0],[[0,1],[0,1]],[[0,1],[1,1]]).compositeBladeMap[3],[0,0]);
});
