"""Exact bounded Wick contractions and finite Gaussian chain certificates."""
from functools import lru_cache
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def listing(x,lo,hi):
    if not isinstance(x,(list,tuple)) or not lo<=len(x)<=hi:raise ValueError("shape")
    return list(x)
def pairing_count(n):
    if n%2:return 0
    c=1
    for j in range(1,n,2):c*=j
    return c
def wick(cov,labels):
    @lru_cache(None)
    def pair(a):
        if not a:return 1,1
        if len(a)%2:return 0,0
        w,c=0,0
        for j in range(1,len(a)):
            v,k=pair(a[1:j]+a[j+1:]);w+=cov[a[0]][a[j]]*v;c+=k
        return w,c
    labels=tuple(labels);moment,count=pair(labels);branches=[]
    if labels and len(labels)%2==0:
        for j in range(1,len(labels)):
            v,c=pair(labels[1:j]+labels[j+1:]);w=cov[labels[0]][labels[j]]
            branches.append([j,w,v,c,w*v])
    if count!=pairing_count(len(labels)) or (branches and sum(b[4] for b in branches)!=moment):raise ArithmeticError("pairing certificate")
    return dict(momentNumerator=moment,pairingCount=count,branches=branches)
def formal_wick_certificate(covariance,labels):
    a=listing(covariance,1,8);n=len(a);cov=[[integer(x,-8,8) for x in listing(row,n,n)] for row in a]
    if any(cov[i][j]!=cov[j][i] for i in range(n) for j in range(n)):raise ValueError("symmetric matrix required")
    return wick(cov,[integer(x,0,n-1) for x in listing(labels,0,10)])
def gaussian_chain_certificate(mass_squared,path,labels):
    m=integer(mass_squared,0,4);q=[integer(x,-8,8) for x in listing(path,1,8)];n=len(q);a=2+m
    l=[integer(x,0,n-1) for x in listing(labels,0,4)];theta=[1,a]
    for j in range(2,n+1):
        theta.append(a*theta[j-1]-theta[j-2])
        if theta[j]<=theta[j-1]:raise ArithmeticError("positive continuant")
    det=theta[n];precision=[[a if i==j else -1 if abs(i-j)==1 else 0 for j in range(n)] for i in range(n)]
    inv=[[theta[min(i,j)]*theta[n-1-max(i,j)] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            if a*inv[i][j]-(inv[i-1][j] if i else 0)-(inv[i+1][j] if i+1<n else 0)!=(det if i==j else 0):raise ArithmeticError("inverse certificate")
    action=q[0]**2+q[-1]**2+m*sum(x*x for x in q)+sum((q[i]-q[i-1])**2 for i in range(1,n))
    quadratic=sum(q[i]*precision[i][j]*q[j] for i in range(n) for j in range(n))
    if action!=quadratic or action<0:raise ArithmeticError("action certificate")
    return dict(continuants=theta,determinant=det,precision=precision,inverseNumerators=inv,twiceAction=action,normalizationSquared=[1,det],**wick(inv,l),momentDenominator=1 if len(l)%2 else det**(len(l)//2))
