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
