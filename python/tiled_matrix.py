"""Deterministic bounded tiled dense products and fixed-tree/accurate scans."""
from math import isfinite
MIN=2.**-450;MAX=2.**450
def scalar(x):
    if type(x) not in (int,float) or not -MAX<=x<=MAX or not isfinite(x):raise ValueError('Outside safe product domain')
    v=float(x)
    if x!=0 and (v==0 or abs(v)<MIN):raise ValueError('Outside safe product domain')
    return v if v else 0.
def count(x,l,h):
    if type(x) is not int or not l<=x<=h:raise ValueError('Invalid bounded dimension')
    return x
def vector(x,n):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError('Invalid vector shape')
    return [scalar(v) for v in x]
def split(x):
    t=134217729*x;h=t-(t-x);return h,x-h
def product(a,b):
    p=a*b;ah,al=split(a);bh,bl=split(b)
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def accumulate(s,c,i,v):
    t=s[i]+v;c[i]+=(s[i]-t)+v if abs(s[i])>=abs(v) else (v-t)+s[i];s[i]=t
def add_expansion(partials,v):
    j=0
    for y in partials:
        if abs(v)<abs(y):v,y=y,v
        h=v+y;l=y-(h-v)
        if l!=0:partials[j]=l;j+=1
        v=h
    del partials[j:];partials.append(v)
def expansion_value(xs):
    s=c=0.
    for x in xs:
        t=s+x;c+=(s-t)+x if abs(s)>=abs(x) else (x-t)+s;s=t
    v=s+c;return v if v else 0.
def exact_dot(a,b,k,n,i,j):
    e=[]
    for h in range(k):
        p,q=product(a[i*k+h],b[h*n+j]);add_expansion(e,p);add_expansion(e,q)
    return expansion_value(e)
def tiled_matmul(a,b,m,k,n,tile=32):
    count(m,1,512);count(k,1,512);count(n,1,512);count(tile,1,64)
    A=vector(a,m*k);B=vector(b,k*n);s=[0.]*(m*n);c=s.copy();mass=s.copy()
    ah,al=zip(*map(split,A));bh,bl=zip(*map(split,B))
    for ii in range(0,m,tile):
      for jj in range(0,n,tile):
       for kk in range(0,k,tile):
        for i in range(ii,min(ii+tile,m)):
         for h in range(kk,min(kk+tile,k)):
          ai=i*k+h;av=A[ai];x,y=ah[ai],al[ai]
          for j in range(jj,min(jj+tile,n)):
           bi=h*n+j;o=i*n+j;p=av*B[bi];u,v=bh[bi],bl[bi];e=y*v-(((p-x*u)-y*u)-x*v)
           accumulate(s,c,o,p);accumulate(s,c,o,e);mass[o]+=abs(p)
    recovered=0;values=[]
    for o,v in enumerate(s):
        x=v+c[o]
        if mass[o]>0 and abs(x)<=mass[o]*1e-8:x=exact_dot(A,B,k,n,o//n,o%n);recovered+=1
        values.append(x if x else 0.)
    return dict(values=values,rows=m,cols=n,products=m*k*n,recovered=recovered,mode='scalar',workers=1)
def input_vector(x):
    if not isinstance(x,(list,tuple)):raise ValueError('Expected vector')
    count(len(x),1,1048576);return vector(x,len(x))
def tree(x):
    length=1
    while length<len(x):length*=2
    v=list(x)+[0.]*(length-len(x));step=1
    while step<length:
        for j in range(2*step-1,length,2*step):v[j]=v[j-step]+v[j]
        step*=2
    return v
def deterministic_reduction(values):
    x=input_vector(values);v=tree(x);e=[];sequential=0.
    for t in x:sequential+=t;add_expansion(e,t)
    return dict(sequential=sequential if sequential else 0.,tree=v[-1] if v[-1] else 0.,accurate=expansion_value(e),treeAdds=len(v)-1)
def deterministic_scan(values):
    x=input_vector(values);v=tree(x);length=len(v);v[-1]=0.;step=length//2
    while step>=1:
        for j in range(2*step-1,length,2*step):t=v[j-step];v[j-step]=v[j];v[j]=v[j]+t
        step//=2
    e=[];accurate=[];result=[]
    for i,t in enumerate(x):
        z=v[i]+t;result.append(z if z else 0.);add_expansion(e,t);accurate.append(expansion_value(e))
    return dict(tree=result,accurate=accurate,treeAdds=2*(length-1)+len(x))
