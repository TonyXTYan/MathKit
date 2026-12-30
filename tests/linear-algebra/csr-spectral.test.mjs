import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import * as m from '@tonyxtyan/mathkit/linear-algebra';
function unpack(a){
  const [rows,cols,nnz]=a,o=4+rows;
  return [{rows,cols,rowPtr:a.slice(3,o),columns:a.slice(o,o+nnz),values:a.slice(o+nnz,o+2*nnz)},a.slice(o+2*nnz)];
}
function pack(a){return [a.rows,a.cols,a.values.length,...a.rowPtr,...a.columns,...a.values];}
const lines=f=>fs.readFileSync(new URL(f,import.meta.url),'utf8').trim().split('\n');
test('canonical CSR and exact dense SymPy reference',()=>{
  for(const line of lines('./csr-exact-fixtures.tsv')){
    const [op,args,want]=line.split('\t'),[a,rest]=unpack(args.split(',').map(Number));let got;
    if(op==='matvec')got=m.csrMatvecExact(a,rest);
    else if(op==='transpose')got=pack(m.csrTransposeExact(a));
    else{const r=m.csrRayleighCertificate(a,rest);got=[...r.rayleigh,...r.residualSquared,r.normSquared,+r.exactEigenpair,r.lower,r.upper,...r.image];}
    assert.deepEqual(got.map(BigInt),want.split(',').map(BigInt),line.slice(0,200));
  }
});
test('100-digit power and CG references including true residual and bounds',()=>{
  for(const line of lines('./csr-numeric-fixtures.tsv')){
    const [op,args,meta,want,tol]=line.split('\t'),[a,rest]=unpack(args.split(',').map(Number)),[status,it,lo,hi]=meta.split(',');
    const r=op==='power'?m.csrPowerSequence(a,rest.slice(1),rest[0]):m.csrConjugateGradient(a,rest.slice(2),rest[0],rest[1]);
    assert.deepEqual([r.status,r.iterations,r.lower,r.upper],[status,+it,+lo,+hi],line.slice(0,200));
    const got=op==='power'?[...r.vector,...r.trace.flatMap(t=>[t.rayleigh,t.residual])]:[...r.solution,...r.trace.flatMap(t=>[t.residual,t.errorBound])];
    const w=want.split(',').map(Number),e=tol.split(',').map(Number);
    assert.equal(got.length,w.length);
    got.forEach((v,i)=>assert.ok(Math.abs(v-w[i])<=e[i],line.slice(0,200)+' '+i+' '+v+' != '+w[i]));
  }
});
test('CSR malformed pointers, duplicates, explicit zero, spectral and SPD domain',()=>{
  const a={rows:2,cols:2,rowPtr:[0,2,4],columns:[0,1,0,1],values:[2,1,1,2]};
  const clone=m.canonicalCsr(a);clone.values[0]=0;assert.equal(a.values[0],2);
  for(const b of [{...a,rows:0},{...a,rowPtr:[0,3,2]},{...a,rowPtr:[1,2,4]},{...a,columns:[0,0,0,1]},{...a,columns:[1,0,0,1]},{...a,columns:[0,2,0,1]},{...a,values:[2,0,1,2]},{...a,values:[2,1.1,1,2]},{...a,values:[2,NaN,1,2]}])assert.throws(()=>m.canonicalCsr(b),RangeError);
  assert.throws(()=>m.csrRayleighCertificate(a,[0,0]));
  assert.throws(()=>m.csrRayleighCertificate({...a,values:[2,1,2,2]},[1,1]));
  assert.throws(()=>m.csrRayleighCertificate({...a,values:[1001,1,1,2]},[1,1]));
  assert.throws(()=>m.csrPowerSequence(a,[1,1],129));
  assert.throws(()=>m.csrPowerSequence(a,[0,0],1));
  assert.throws(()=>m.csrConjugateGradient({...a,values:[1,1,1,2]},[1,2],3,1e-8)); // SPD but not strictly DD
  assert.throws(()=>m.csrConjugateGradient(a,[1,2],3,0));
  assert.throws(()=>m.csrConjugateGradient(a,[1,2],3,NaN));
  assert.deepEqual(m.csrMatvecExact({rows:2,cols:3,rowPtr:[0,0,0],columns:[],values:[]},[1,2,3]),[0,0]);
});

test('exact initial nullspace, signed true residual and conservative CG stop',()=>{
  const nullA={rows:3,cols:3,rowPtr:[0,3,6,9],columns:[0,1,2,0,1,2,0,1,2],values:[1,2,-3,2,4,-6,-3,-6,9]};
  for(const initial of [[1,1,1],[-1,-1,-1],[2,2,2]]){
    const p=m.csrPowerSequence(nullA,initial,128);
    assert.equal(p.status,'zero-image');assert.equal(p.iterations,0);assert.deepEqual(p.trace,[{rayleigh:0,residual:0}]);
  }
  const a={rows:2,cols:2,rowPtr:[0,2,4],columns:[0,1,0,1],values:[954,-953,-953,954]};
  assert.equal(m.csrConjugateGradient(a,[1,2],0,1-2**-53).status,'iterations');
  for(const b of [[709868,782892],[-709868,-782892],[782892,709868]]){
    const p=m.csrConjugateGradient(a,b,2,1e-12),last=p.trace.at(-1);
    assert.equal(p.status,'iterations');
    assert.ok(Math.abs(last.residual-1.0701193052383245e-6)<3e-21);
    assert.ok(last.residual>Math.hypot(...b)*1e-12);
    const q=m.csrConjugateGradient(a,b,128,1e-12);assert.equal(q.status,'converged');assert.ok(q.trace.at(-1).residual<=Math.hypot(...b)*1e-12);
  }
  for(const b of [1,-1]){
    const p=m.csrConjugateGradient({rows:1,cols:1,rowPtr:[0,1],columns:[0],values:[3]},[b],4,1e-12);
    assert.equal(p.trace.at(-1).residual,2**-54);assert.equal(p.trace.at(-1).errorBound,2**-54/3);
  }
});
