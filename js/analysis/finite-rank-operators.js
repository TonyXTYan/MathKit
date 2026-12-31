// Exact finite-rank integral operators in the shifted Legendre basis on [0,1].
const D=45045n, D2=D*D, D3=D2*D;
function integer(x,a,b){if(!Number.isInteger(x)||x<a||x>b)throw new RangeError('bounded integer');return x;}
function vec(v,n){if(!Array.isArray(v)||v.length!==n)throw new RangeError('matching vector');return Array.from(v,x=>BigInt(integer(x,-1000,1000)));}
function matrix(C){if(!Array.isArray(C))throw new RangeError('square kernel');const n=integer(C.length,1,8);return Array.from(C,r=>vec(r,n));}
const seq=n=>Array.from({length:n},(_,i)=>i);
const sum=v=>v.reduce((a,b)=>a+b,0n);
function gcd(a,b){if(a<0n)a=-a;while(b!==0n){const t=a%b;a=b;b=t;}return a;}
function q(a,b=1n){const g=gcd(a,b);return [String(a/g),String(b/g)];}
const weights=n=>seq(n).map(i=>D/BigInt(2*i+1));
function apply(C,f,w){return C.map(r=>sum(r.map((c,j)=>w[j]*c*f[j])));}
function norm(v,w){return sum(v.map((x,i)=>w[i]*x*x));}
function inner(a,b,w){return sum(a.map((x,i)=>w[i]*x*b[i]));}
function hs(C,w){return sum(C.map((r,i)=>sum(r.map((c,j)=>w[i]*w[j]*c*c))));}
function transpose(C){return seq(C.length).map(i=>C.map(r=>r[i]));}
function mismatch(C){for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(C[i][j]!==C[j][i])return [i,j];return null;}
function truncate(C,m){return C.map((r,i)=>r.map((c,j)=>i<m&&j<m?c:0n));}
function subtract(A,B){return A.map((r,i)=>r.map((c,j)=>c-B[i][j]));}
function rowChecks(C,f,w,a,nf){
 return C.map((r,i)=>{
  let cross=0n;
  for(let j=0;j<r.length;j++)for(let k=j+1;k<r.length;k++){const z=r[j]*f[k]-r[k]*f[j];cross+=w[j]*w[k]*z*z;}
  const slack=norm(r,w)*nf-a[i]*a[i];
  if(slack<0n||slack!==cross)throw new Error('Cauchy certificate failure');
  return cross;
 });
}
export function finiteRankOperator(C,f,g,retained){
 const A=matrix(C),n=A.length;f=vec(f,n);g=vec(g,n);retained=integer(retained,0,n);const w=weights(n),B=transpose(A),T=truncate(A,retained),R=subtract(A,T);
 const af=apply(A,f,w),ag=apply(B,g,w),tf=apply(T,f,w),rf=apply(R,f,w),nf=norm(f,w),ng=norm(g,w);
 const lhs=inner(g,af,w),rhs=inner(ag,f,w),ha=hs(A,w),ht=hs(T,w),hr=hs(R,w),na=norm(af,w),nr=norm(rf,w);
 const rows=rowChecks(A,f,w,af,nf),rrows=rowChecks(R,f,w,rf,nf),sa=ha*nf-na,sr=hr*nf-nr;
 const truncation=seq(n+1).map(m=>hs(subtract(A,truncate(A,m)),w));
 if(lhs!==rhs||ha!==ht+hr||af.some((v,i)=>v!==tf[i]+rf[i])||sa!==inner(rows,seq(n).map(()=>1n),w)||sr!==inner(rrows,seq(n).map(()=>1n),w)||truncation.some((v,i)=>i>0&&v>truncation[i-1])||truncation[n]!==0n)throw new Error('operator certificate failure');
 const diff=mismatch(A),tdiff=mismatch(T);
 return {dimension:n,basis:'shifted-legendre-L2-0-1',retained,weights:w.map(v=>q(v,D)),
 inputNormSquared:q(nf,D),testNormSquared:q(ng,D),action:af.map(v=>q(v,D)),adjointAction:ag.map(v=>q(v,D)),
 retainedAction:tf.map(v=>q(v,D)),residualAction:rf.map(v=>q(v,D)),
 pairing:q(lhs,D2),adjointPairing:q(rhs,D2),selfAdjoint:diff===null,selfAdjointMismatch:diff,retainedSelfAdjoint:tdiff===null,
 hilbertSchmidtSquared:q(ha,D2),retainedHilbertSchmidtSquared:q(ht,D2),residualHilbertSchmidtSquared:q(hr,D2),
 actionNormSquared:q(na,D3),residualActionNormSquared:q(nr,D3),actionBoundSquared:q(ha*nf,D3),residualBoundSquared:q(hr*nf,D3),
 actionBoundSlack:q(sa,D3),residualBoundSlack:q(sr,D3),rowCauchySlacks:rows.map(v=>q(v,D2)),residualRowCauchySlacks:rrows.map(v=>q(v,D2)),
 truncationResidualHilbertSchmidtSquared:truncation.map(v=>q(v,D2)),certificateValid:true};
}
