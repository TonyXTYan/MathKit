// Exact bounded open Toda Lax matrices and one-soliton KdV tanh-coordinate.
const integer=(x,cap)=>Number.isSafeInteger(x)&&Math.abs(x)<=cap;
const vec=(a,n)=>Array.isArray(a)&&a.length===n&&Array.from(a).every(x=>integer(x,100));
const matrix=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)+0));
const mul=(A,B)=>matrix(A.length,(i,j)=>A[i].reduce((acc,x,k)=>acc+x*B[k][j],0));
const trace=A=>A.reduce((acc,row,i)=>acc+row[i],0);
export function todaLax(a,b,scale) {
  if(!Array.isArray(b)||b.length<2||b.length>4||!vec(b,b.length)||!vec(a,b.length-1)||!integer(scale,100)||scale<=0)throw new RangeError('bad Toda coordinates');
  const n=b.length,L=matrix(n,(i,j)=>i===j?b[i]:Math.abs(i-j)===1?a[Math.min(i,j)]:0);
  const B=matrix(n,(i,j)=>j===i+1?a[i]:i===j+1?-a[j]:0);
  const BL=mul(B,L),LB=mul(L,B),Ldot=matrix(n,(i,j)=>BL[i][j]-LB[i][j]);
  const aDot=a.map((_,i)=>Ldot[i][i+1]),bDot=b.map((_,i)=>Ldot[i][i]);
  let P=matrix(n,(i,j)=>i===j?1:0);
  const moments=[];
  for(let m=1;m<=n;m++){
    const Q=mul(P,L);
    moments.push([m,trace(Q),scale**m,m*trace(mul(P,Ldot)),scale**(m+1)]);
    P=Q;
  }
  let old=1,cur=b[0]+0,oldDot=0,curDot=bDot[0];
  for(let i=1;i<n;i++){
    const next=b[i]*cur-a[i-1]**2*old;
    const nextDot=bDot[i]*cur+b[i]*curDot-2*a[i-1]*aDot[i-1]*old-a[i-1]**2*oldDot;
    [old,cur,oldDot,curDot]=[cur,next,curDot,nextDot];
  }
  return {L,B,Ldot,aDot,bDot,scale,derivativeScale:scale*scale,moments,determinant:[cur+0,scale**n,curDot+0,scale**(n+1)]};
}
export function kdvSoliton(p,q,s) {
  if(!integer(p,20)||p<=0||!integer(q,20)||!integer(s,20)||s<=0||Math.abs(q)>s)throw new RangeError('bad KdV tanh-coordinate');
  q+=0;
  const z=q*q,w=s*s-z,p5=p**5;
  const u=2*p*p*w,ux=-4*p**3*q*w,uxx=-4*p**4*w*(s*s-3*z);
  const ut=16*p5*q*w,uxxx=16*p5*q*w*(2*s*s-3*z),nonlinear=-48*p5*q*w*w;
  const pair=(a,b)=>[a+0,b];
  return {u:pair(u,s**4),ux:pair(ux,s**6),uxx:pair(uxx,s**8),uxxx:pair(uxxx,s**10),ut:pair(ut,s**8),
    nonlinear:pair(nonlinear,s**10),residual:pair(ut*s*s+uxxx+nonlinear,s**10),
    speed:[4*p*p,s*s],mass:[4*p,s],l2:[16*p**3,3*s**3],hamiltonian:[-32*p5,5*s**5]};
}
