import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {simplicialHomology as H,simplicialCircleDegree as D} from '../../js/topology/index.js';
const csv=v=>v.join(','),group=v=>v.length?v.map(csv).join(';'):'-',groups=v=>v.map(group).join('/');
const matrix=v=>v.length?v.map(group).join('~'):'-';
const rows=r=>[groups(r.simplices),r.boundaryMatrices.map(matrix).join('/'),csv(r.ranks),csv(r.betti),String(r.euler),groups(r.cycleBasis),groups(r.boundaryBasis),groups(r.homologyRepresentatives)];
const drows=r=>[csv(r.steps),csv(r.edgeCoefficients),String(r.degree),String(r.collapsedEdges),String(r.netSteps)];
const ints=s=>s.split(',').map(Number);
test('120 shared certificates, each independently checked by exact oracle',()=>{
 const lines=readFileSync(new URL('../fixtures/simplicial-homology.txt',import.meta.url),'utf8').trim().split('\n');assert.equal(lines.length,120);
 for(const line of lines){const f=line.split('|');if(f[0]==='H')assert.deepEqual(rows(H(f[1]==='-'?[]:f[1].split(';').map(ints))),f.slice(2));else assert.deepEqual(drows(D(Number(f[1]),ints(f[2]))),f.slice(3));}
});
test('invalid simplices and invalid target maps rejected',()=>{
 for(const f of [[[1,1]],[[1,2,3,4]],[[]],[[true]],[[NaN]],[[32]],[[1.5]],Array(33).fill([0]),[Array(2)]])assert.throws(()=>H(f),RangeError);
 for(const p of [[0,1],[0,2,0],[0,0.5,0],[true,true],[0,4,0],Array(258).fill(0)])assert.throws(()=>D(4,p),RangeError);
 for(const n of [2,33,true,3.5])assert.throws(()=>D(n,[0,0]),RangeError);
 assert.deepEqual(H([]).betti,[0,0,0]);assert.deepEqual(H([[0,1],[1,2],[2,0]]).betti,[1,1,0]);assert.deepEqual(H([[0,1,2]]).betti,[1,0,0]);
 assert.equal(D(3,[0,1,2,0]).degree,1);assert.equal(D(3,[0,2,1,0]).degree,-1);assert.equal(D(3,[0,0]).collapsedEdges,1);
});
