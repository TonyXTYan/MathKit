"""Exact bounded open Toda and KdV soliton reference."""
def _integer(x,cap):return type(x) is int and abs(x)<=cap
def _vec(a,n):return isinstance(a,(tuple,list)) and len(a)==n and all(_integer(x,100) for x in a)
def _matrix(n,f):return [[f(i,j) for j in range(n)] for i in range(n)]
def _mul(A,B):return _matrix(len(A),lambda i,j:sum(x*B[k][j] for k,x in enumerate(A[i])))
def _trace(A):return sum(r[i] for i,r in enumerate(A))
def toda_lax(a,b,scale):
    if not isinstance(b,(tuple,list)) or not 2<=len(b)<=4 or not _vec(b,len(b)) or not _vec(a,len(b)-1) or not _integer(scale,100) or scale<=0:raise ValueError('bad Toda coordinates')
    n=len(b);L=_matrix(n,lambda i,j:b[i] if i==j else a[min(i,j)] if abs(i-j)==1 else 0);B=_matrix(n,lambda i,j:a[i] if j==i+1 else -a[j] if i==j+1 else 0)
    BL,LB=_mul(B,L),_mul(L,B);Ldot=_matrix(n,lambda i,j:BL[i][j]-LB[i][j]);aDot=[Ldot[i][i+1] for i in range(n-1)];bDot=[Ldot[i][i] for i in range(n)]
    P=_matrix(n,lambda i,j:int(i==j));moments=[]
    for m in range(1,n+1):
        Q=_mul(P,L);moments.append([m,_trace(Q),scale**m,m*_trace(_mul(P,Ldot)),scale**(m+1)]);P=Q
    old,cur,oldDot,curDot=1,b[0],0,bDot[0]
    for i in range(1,n):
        nxt=b[i]*cur-a[i-1]**2*old
        nxtDot=bDot[i]*cur+b[i]*curDot-2*a[i-1]*aDot[i-1]*old-a[i-1]**2*oldDot
        old,cur,oldDot,curDot=cur,nxt,curDot,nxtDot
    return dict(L=L,B=B,Ldot=Ldot,aDot=aDot,bDot=bDot,scale=scale,derivativeScale=scale**2,moments=moments,determinant=[cur,scale**n,curDot,scale**(n+1)])
def kdv_soliton(p,q,s):
    if not all(_integer(x,20) for x in (p,q,s)) or p<=0 or s<=0 or abs(q)>s:raise ValueError('bad KdV tanh-coordinate')
    z=q*q;w=s*s-z;p5=p**5
    u=2*p*p*w;ux=-4*p**3*q*w;uxx=-4*p**4*w*(s*s-3*z);ut=16*p5*q*w;uxxx=16*p5*q*w*(2*s*s-3*z);nonlinear=-48*p5*q*w*w
    return dict(u=[u,s**4],ux=[ux,s**6],uxx=[uxx,s**8],uxxx=[uxxx,s**10],ut=[ut,s**8],nonlinear=[nonlinear,s**10],residual=[ut*s*s+uxxx+nonlinear,s**10],speed=[4*p*p,s*s],mass=[4*p,s],l2=[16*p**3,3*s**3],hamiltonian=[-32*p5,5*s**5])
