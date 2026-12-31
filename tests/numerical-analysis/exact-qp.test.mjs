import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {boxQuadraticProgram,boxQuadraticCertificate,simplexQuadraticProgram,simplexQuadraticCertificate} from '../../js/numerical-analysis/exact-qp.js';
const v=s=>s.split(','),ints=s=>v(s).map(Number),matrix=s=>s.split(';').map(ints);
test('61 independent exact QP fixtures',()=>{
 for(let k=1;k<=2;k++)for(const line of readFileSync(new URL(`./exact-qp-fixtures-${k}.txt`,import.meta.url),'utf8').trim().split('\n')){
 const [kind,A,b,p1,p2,status,margin,x,g,d1,d2,state,obj,quad,lin,patterns,solves,pat,index]=line.split('|'),Q=matrix(A),B=ints(b);
 const r=kind==='b'?boxQuadraticProgram(Q,B,ints(p1),ints(p2)):simplexQuadraticProgram(Q,B,+p1);
 assert.equal(r.status,status);assert.equal(r.convexityMargin,+margin);assert.ok(r.certificateValid);
 if(status==='infeasible'){if(kind==='b')assert.equal(r.index,+index);continue;}
 assert.deepEqual(r.x,v(x));assert.deepEqual(r.gradient,v(g));assert.deepEqual(r.activeState,v(state));assert.equal(r.objective,obj);assert.equal(r.quadraticEnergy,quad);assert.equal(r.linearEnergy,lin);assert.equal(r.patternsChecked,+patterns);assert.equal(r.systemsSolved,+solves);
 if(kind==='b'){assert.deepEqual(r.lowerMultipliers,v(d1));assert.deepEqual(r.upperMultipliers,v(d2));assert.deepEqual(r.searchPattern,v(pat));assert.ok(boxQuadraticCertificate(Q,B,ints(p1),ints(p2),r.x).certificateValid);}
 else{assert.equal(r.lambda,d1);assert.deepEqual(r.nonnegativeMultipliers,v(d2));assert.deepEqual(r.searchSupport,pat==='_'?[]:ints(pat));assert.ok(simplexQuadraticCertificate(Q,B,+p1,r.x,r.lambda).certificateValid);}
 }
});
test('candidate and strict domain guards; degenerate fixed/zero mass',()=>{
 const Q=[[1,0],[0,1]],b=[0,0];
 for(const x of [['-1','2'],['1','1'],['0','1']])assert.equal(simplexQuadraticCertificate(Q,b,1,x).certificateValid,false);
 assert.ok(simplexQuadraticCertificate(Q,b,1,['1/2','1/2'],'-1/2').certificateValid);
 assert.equal(simplexQuadraticCertificate(Q,b,1,['1/2','1/2'],'0').certificateValid,false);
 assert.equal(boxQuadraticCertificate(Q,b,[0,0],[1,1],['-1','0']).certificateValid,false);
 assert.equal(boxQuadraticCertificate(Q,b,[1,0],[0,1],['0','0']).certificateValid,false);
 for(const x of [['2/4','1/2'],['-0','1'],['65','0'],['1/999999937','1/999999929'],Array(2)])assert.throws(()=>simplexQuadraticCertificate(Q,b,1,x));
 assert.throws(()=>simplexQuadraticCertificate(Q,b,1,['1/2','1/2'],'10001'));
 assert.throws(()=>simplexQuadraticCertificate(Q,b,1,['1/999999937','0'],'1/999999929'));
 for(const a of [[],[[0]],[[1,1],[1,1]],[[2,1],[0,2]],[[17]],[[true]],[[1.5]]])assert.throws(()=>simplexQuadraticProgram(a,[0],1));
 const zero=simplexQuadraticProgram(Q,[5,-5],0);assert.equal(zero.lambda,'5');assert.equal(zero.systemsSolved,0);assert.deepEqual(zero.nonnegativeMultipliers,['10','0']);
 const fixed=boxQuadraticProgram(Q,[5,-5],[1,2],[1,2]);assert.deepEqual(fixed.activeState,['fixed','fixed']);assert.deepEqual(fixed.lowerMultipliers,['6','0']);assert.deepEqual(fixed.upperMultipliers,['0','3']);
});
