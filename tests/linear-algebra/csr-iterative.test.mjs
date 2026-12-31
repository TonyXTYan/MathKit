import {test} from 'node:test';import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';
import {canonicalRealCsr,csrMatvecReal,csrGmres,csrStationary} from '@tonyxtyan/mathkit/linear-algebra';
const vec=s=>s===''?[]:s.split(',').map(Number),norm=x=>Math.hypot(...x);
const csr=a=>{const rowPtr=[0],columns=[],values=[];for(const row of a){row.forEach((v,j)=>{if(v!==0){columns.push(j);values.push(v);}});rowPtr.push(values.length);}return {rows:a.length,cols:a[0].length,rowPtr,columns,values};};
test('independent real sparse solve references',()=>{
 for(const line of readFileSync(new URL('../fixtures-csr-iterative.txt',import.meta.url),'utf8').trimEnd().split('\n')){
  const[k,n,p,c,v,b,re,mi,tol,pre,status,ref]=line.split('|'),m={rows:+n,cols:+n,rowPtr:vec(p),columns:vec(c),values:vec(v)},rhs=vec(b);
  const r=k==='G'?csrGmres(m,rhs,+re,+mi,+tol,pre):csrStationary(m,rhs,pre,+mi,+tol);
  if(status==='converged'){
   assert.equal(r.status,status,line);const x=vec(ref);assert.ok(norm(r.solution.map((v,i)=>(v-x[i])/Math.max(1e-300,norm(x))))<2e-6,line);assert.ok(r.trace.at(-1).relativeResidual<=+tol);
   if(k==='G')assert.equal(r.matvecs,2*r.iterations);else assert.equal(r.matvecs,r.iterations);
   assert.equal(r.trace.length,r.iterations+1);
  } else assert.notEqual(r.status,'converged',line);
  assert.ok(Math.abs(norm(r.residualVector)-r.trace.at(-1).residual)<=2e-15*Math.max(1e-290,r.trace.at(-1).residual));
  if(r.arnoldi){const {basis:V,preconditionedBasis:Z,hessenberg:H}=r.arnoldi;assert.equal(Z.length,H.length);
   const scale=2**Math.floor(Math.log2(Math.max(...m.values.map(Math.abs),0)||1)),a={...m,values:m.values.map(x=>x/scale)};
   for(let j=0;j<H.length;j++){
    // Direct dense-from-CSR reference; do not use the implementation itself.
    const av=Array.from({length:+n},(_,i)=>{let s=0;for(let k=m.rowPtr[i];k<m.rowPtr[i+1];k++)s+=a.values[k]*Z[j][m.columns[k]];return s;});
    const rec=av.map((_,k)=>H[j].reduce((s,h,i)=>s+(V[i]?.[k]??0)*h,0));
    assert.ok(norm(av.map((x,i)=>x-rec[i]))<=2e-10*Math.max(1e-200,norm(av)),line);
   }
   for(let i=0;i<V.length;i++)for(let j=0;j<=i;j++)assert.ok(Math.abs(V[i].reduce((s,v,k)=>s+v*V[j][k],0)-(i===j?1:0))<1e-9,line);
  }
 }
});
test('stored residual, real cancellation, failure/zero and topology guards',()=>{
 assert.deepEqual(csrMatvecReal(csr([[1e100,1,-1e100],[0,.25,0]]),[1,1,1]),[1,.25]);
 const a=csr([[3]]),r=csrGmres(a,[1],1,4,1e-12);assert.equal(r.status,'converged');assert.equal(r.solution[0],1/3);assert.equal(r.residualVector[0],2**-54);
 assert.equal(csrGmres(csr([[0,0],[0,0]]),[0,0]).status,'converged');
 assert.equal(csrGmres(csr([[0,0],[0,0]]),[1,0]).status,'breakdown');
 assert.equal(csrGmres(csr([[1,1],[1,1]]),[2,2],2,20,1e-12).status,'converged');
 assert.notEqual(csrGmres(csr([[1,1],[1,1]]),[1,2],2,20,1e-12).status,'converged');
 assert.equal(csrGmres(csr([[1,0],[0,1]]),[1,2],2,0).status,'iterationLimit');
 assert.equal(csrGmres(csr([[-3,0],[0,2]]),[1,2],2,20,1e-12,'diagonal').status,'converged');
 for(const f of [()=>csrGmres(csr([[0,1],[1,0]]),[1,2],2,20,1e-8,'diagonal'),()=>csrStationary(csr([[0,1],[1,0]]),[1,2]),()=>csrGmres(csr([[1e-20,1],[1,1]]),[1,2],2,20,1e-8,'diagonal'),()=>canonicalRealCsr({...a,values:[0]}),()=>canonicalRealCsr({...a,values:[NaN]}),()=>canonicalRealCsr({...a,columns:[1]}),()=>csrGmres(a,[1],0),()=>csrGmres(a,[1],1,1,0),()=>csrGmres(csr([[1,2]]),[1,2])])assert.throws(f);
});
