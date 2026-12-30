import {test} from 'node:test';import assert from 'node:assert/strict';import {readdirSync,readFileSync} from 'node:fs';
import {pivotedLU,pivotedQR,leastSquaresQR,solvePivotedLU,basisProjection,solveLinear} from '../../js/linear-algebra/index.js';
const arr=s=>s.split(',').map(Number),rows=(a,n)=>Array.from({length:a.length/n},(_,i)=>a.slice(i*n,(i+1)*n));
const norm=a=>Math.hypot(...a),flat=A=>A.flat(),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),col=(A,j)=>A.map(r=>r[j]);
const near=(a,b,t)=>norm(a.map((x,i)=>x-b[i]))<=t*Math.max(1,norm(b));
function verifyFactor(A,f,qr){
 const m=A.length,n=A[0].length,k=Math.min(m,n),S=A.map(r=>r.map(x=>x/f.scale)),L=qr?f.Q:f.L,U=qr?f.R:f.U;
 assert.deepEqual(f.permutation.slice().sort((a,b)=>a-b),Array.from({length:qr?n:m},(_,i)=>i));
 const expected=S.map((r,i)=>r.map((_,j)=>qr?S[i][f.permutation[j]]:S[f.permutation[i]][j]));
 const got=L.map(r=>Array.from({length:n},(_,j)=>dot(r,col(U,j))));
 assert.ok(near(flat(got),flat(expected),2e-12));assert.ok(f.factorResidual<2e-12);
 if(qr){const gram=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>dot(col(L,i),col(L,j))));assert.ok(near(flat(gram),flat(Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>+(i===j)))),2e-12));assert.ok(f.orthogonalityResidual<2e-12);}
 else{assert.ok(L.every((r,i)=>r.every((x,j)=>j>i?x===0:j===i?x===1:true)));assert.ok(U.every((r,i)=>r.every((x,j)=>j<i?x===0:true)));}
}
test('independent factor and high precision solves',()=>{
 let cases=0;
 for(const f of readdirSync(new URL('../fixtures/',import.meta.url)).filter(x=>x.startsWith('pivoted-factorizations-'))){
  for(const line of readFileSync(new URL('../fixtures/'+f,import.meta.url),'utf8').trim().split('\n')){
   cases++;const p=line.split('|'),m=+p[1],n=+p[2],tol=+p[3],A=rows(arr(p[4]),n);
   if(p[0]==='q'){const q=pivotedQR(A,tol);verifyFactor(A,q,true);assert.equal(q.ambiguous,!!+p[6]);if(!q.ambiguous)assert.equal(q.rank,+p[5]);}
   else if(p[0]==='u'){const l=pivotedLU(A,tol);verifyFactor(A,l,false);assert.equal(l.fullRank,!!+p[5]);assert.equal(l.ambiguous,!!+p[6]);}
   else{
    const b=arr(p[5]),ls=p[6]==='ls',g=(ls?leastSquaresQR:solvePivotedLU)(A,b,tol),ref=arr(p[7]),bscale=Math.max(...b.map(Math.abs))||1,ratio=bscale/g.factor.scale;
    assert.ok(near(g.coefficients.map(v=>v/ratio),ref.map(v=>v/ratio),+p[8]),line.slice(0,120));
    const S=A.map(r=>r.map(v=>v/g.factor.scale)),bs=b.map(v=>v/bscale),xs=g.coefficients.map(v=>v/ratio),r=bs.map((v,i)=>v-dot(S[i],xs)),den=norm(flat(S))*norm(xs)+norm(bs);
    assert.ok(Math.abs(g.normalizedResidual-(den===0?0:norm(r)/den))<2e-12);
   }
  }
 }
 assert.equal(cases,163);
});
test('rank, cancellation, finite guards and dimension cap',()=>{
 const I=[[1,0],[0,1]];
 const p=2**53;for(const sign of [1,-1]){const a=[[sign*p,0],[0,sign*(p+1)]];assert.deepEqual(pivotedQR(a).permutation,[0,1]);assert.equal(pivotedQR(a).scale,p);assert.ok(near(leastSquaresQR(a,[p+1,-p]).coefficients,[sign,-sign],1e-12));}
 const orth=leastSquaresQR([[1],[0]],[0,1]);assert.equal(orth.normalizedResidual,1);assert.equal(orth.backwardError,null);assert.equal(orth.orthogonalityResidual,0);
 for(const n of [16,32,64]){const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j===n-1||i===j?1:i>j?-1:0)),b=A.map(r=>r.reduce((a,v)=>a+v,0));assert.equal(pivotedLU(A).growthFactor,2**(n-1));if(n===16)assert.ok(near(solvePivotedLU(A,b).coefficients,Array(n).fill(1),1e-8));else assert.throws(()=>solvePivotedLU(A,b),/backward error/);}assert.deepEqual(pivotedQR(I).permutation,[0,1]);assert.equal(pivotedQR([[1,1],[2,2],[3,3]]).rank,1);
 assert.throws(()=>leastSquaresQR([[1,1],[2,2],[3,3]],[1,2,3]));assert.throws(()=>leastSquaresQR([[1,0,0],[0,1,0]],[1,2]));
 assert.throws(()=>leastSquaresQR([[1],[1],[1],[1]],[1e100,1,1,-1e100]),/projected RHS/);
 assert.equal(solvePivotedLU([[1,1],[0,1]],[1,1]).cancellationRisk,true);
 assert.deepEqual(leastSquaresQR(I,[0,0]).coefficients,[0,0]);
 for(const [sa,sb] of [[1e-100,1e100],[1e100,1e-100]]){const a=[[sa,0],[0,sa]],b=[sb,-sb];for(const solve of [solvePivotedLU,leastSquaresQR])assert.ok(near(solve(a,b).coefficients.map(v=>v/(sb/sa)),[1,-1],1e-12));}
 assert.ok(near(basisProjection([[1,0],[1,1],[1,2]],[1,2,4]).coefficients,[5/6,1.5],1e-12));
 assert.ok(near(solvePivotedLU([[0,2],[1,3]],[4,7]).coefficients,solveLinear([[0,2],[1,3]],[4,7]),1e-12));
 for(const A of [[],[[1],[2,3]],[[NaN]],[[Infinity]],[[Number.MIN_VALUE]],[[1e100,1e-100]],Array.from({length:129},()=>[1])])assert.throws(()=>pivotedQR(A));
 for(const t of [0,-1,NaN,0.51])assert.throws(()=>pivotedQR(I,t));
 assert.throws(()=>leastSquaresQR(I,[1]));assert.throws(()=>solvePivotedLU([[1,0],[0,0]],[1,2]));
 const A=Array.from({length:128},(_,i)=>Array.from({length:128},(_,j)=>i===j?1:j===i+1?.125:i===j+1?-.125:0));
 verifyFactor(A,pivotedQR(A),true);verifyFactor(A,pivotedLU(A),false);
});
