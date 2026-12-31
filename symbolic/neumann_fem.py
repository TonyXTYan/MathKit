"""Independent exact physical weak assembly, dense elimination and cubic integrals."""
from fractions import Fraction as F
from pathlib import Path
import random,sys
import sympy as sp

def integral(p):return sum((v/F(i+1) for i,v in enumerate(p)),F(0))
def mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out
def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def neg(a):return [-x for x in a]
def dense(A,b):
    M=[list(r)+[x] for r,x in zip(A,b)]
    for k in range(len(M)):
        p=next(i for i in range(k,len(M)) if M[i][k]);M[k],M[p]=M[p],M[k]
        pivot=M[k][k];M[k]=[x/pivot for x in M[k]]
        for i in range(len(M)):
            if i==k:continue
            q=M[i][k]
            if q:M[i]=[x-q*y for x,y in zip(M[i],M[k])]
    return [r[-1] for r in M]
def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))
def flat(a):return ','.join(map(str,a))
def rows(a):return ';'.join(flat(x) for x in a)
def reference(force,mode,l,r,trial,do_sympy=False):
    f=list(map(F,force));n=len(f)-1;h=F(1,n);ln=mode[0]=='N';rn=mode[1]=='N';nn=ln and rn
    K=[[F(0) for _ in f] for _ in f];src=[F(0) for _ in f];q=[F(0) for _ in f];el=[];polys=[]
    for i in range(n):
        polynomial=[f[i],f[i+1]-f[i]];polys.append(polynomial)
        loads=[h*integral(mul(polynomial,[1,-1])),h*integral(mul(polynomial,[0,1]))];el.append(loads)
        for j in range(2):
            src[i+j]+=loads[j]
            for k in range(2):K[i+j][i+k]+=F(1 if j==k else -1)/h
    if ln:q[0]=F(l)
    if rn:q[-1]=F(r)
    b=add(src,q);compat=sum(b)
    assembly=[rows(el),flat(K[i][i] for i in range(n+1)),flat(K[i][i+1] for i in range(n)),flat(src),flat(q),flat(b),str(sum(src)),str(compat) if nn else '-',str(int(nn)),str(int(not nn or compat==0))]
    if nn and compat:return '|'.join(assembly+['-'])
    A=[row[:] for row in K];rhs=b[:]
    if nn:A[-1]=[F(1) if i in (0,n) else F(2) for i in range(n+1)];rhs[-1]=F(0)
    else:
        i=0 if not ln else n;A[i]=[F(int(j==i)) for j in range(n+1)];rhs[i]=F(l if i==0 else r)
    u=dense(A,rhs)
    if do_sympy:
        m=sp.Matrix(A);v=sp.Matrix(rhs);assert [F(x) for x in m.inv()*v]==u
    slopes=[(u[i+1]-u[i])/h for i in range(n)]
    residual=[dot(k,u)-v for k,v in zip(K,b)]
    mean=h*sum((u[i]+u[i+1])/2 for i in range(n))
    strain=dot(u,[dot(k,u) for k in K])/2;work=dot(b,u);energy=strain-work
    # Independent integrate f from the natural endpoint, then integrate the
    # derivative continuously. Reference is anchored at the solved left node.
    deriv=F(-l) if ln else F(r)+sum(src)
    p=[deriv];cells=[];v=u[0];rmean=F(0);err=F(0);rstrain=F(0);rwork=F(0)
    for i,poly in enumerate(polys):
        dp=[deriv,-h*poly[0],-h*poly[1]/2]
        cubic=[v,h*dp[0],h*dp[1]/2,h*dp[2]/3]
        cells.append(cubic);v=sum(cubic);assert v==u[i+1]
        deriv=sum(dp);p.append(deriv)
        rmean+=h*integral(cubic)
        errpoly=add(dp,[-slopes[i]])
        err+=h*integral(mul(errpoly,errpoly))
        rstrain+=h*integral(mul(dp,dp))/2
        rwork+=h*integral(mul(poly,cubic))
    rwork+=dot(q,u);re=rstrain-rwork
    assert energy-re==err/2
    solution=[flat(u),flat(slopes),flat(residual),str(mean),str(strain),str(work),str(energy),rows(cells),flat(p),str(rmean),str(-rmean) if nn else '-',str(err),str(re)]
    if trial is None:solution.append('-')
    else:
        t=list(map(F,trial));tr=[dot(k,t)-x for k,x in zip(K,b)];te=dot(t,[dot(k,t) for k in K])/2-dot(b,t)
        d=add(t,neg(u));var=dot(d,[dot(k,d) for k in K])/2
        assert te-energy==var
        tm=h*sum((t[i]+t[i+1])/2 for i in range(n))
        solution.extend([str(te),str(te-energy),str(var),str(tm),flat(tr)])
    return '|'.join(assembly+solution)
def fixture():
    rng=random.Random(191);cases=[([1,1,1],'NN',0,-1,[0,0,0]),([1,1,1],'NN',0,0,None),([1,2,3],'DN',2,1,[2,0,0]),([1,2,3],'ND',2,1,[0,0,1]),([0,0],'NN',0,0,[1000,1000]),([0,0],'DN',1000,0,[1000,1000]),([0,0],'ND',0,-1000,[-1000,-1000]),([1000]*33,'NN',-500,-500,[1000 if i%2 else -1000 for i in range(33)]),([-1000,1000],'NN',1000,-1000,None)]
    for k in range(80):
        n=rng.randint(1,12);f=[rng.randint(-50,50) for _ in range(n+1)];mode=rng.choice(['NN','DN','ND']);l=rng.randint(-30,30);r=rng.randint(-30,30)
        if mode=='NN':
            rem=(f[0]+f[-1]+2*sum(f[1:-1]))%(2*n);f[-1]-=rem;r=-l-(f[0]+f[-1]+2*sum(f[1:-1]))//(2*n)
            if k%5==0:r+=1
        t=[rng.randint(-100,100) for _ in f] if k%3 else None
        if t is not None:
            if mode=='DN':t[0]=l
            if mode=='ND':t[-1]=r
        cases.append((f,mode,l,r,t))
    lines=[]
    for i,(f,mode,l,r,t) in enumerate(cases):
        lines.append('\t'.join([mode,str(l),str(r),flat(f),flat(t) if t is not None else '-',reference(f,mode,l,r,t,i<18 and len(f)<=9)]))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':
    a,b,t=sp.symbols('a b t');q=2*a+b-6*a*t+3*(a-b)*t*t
    assert sp.expand(sp.integrate(q*q,(t,0,1)))==(4*a*a+7*a*b+4*b*b).expand()/5
    assert sp.integrate(q,(t,0,1))==0
    p=(2*a+b)*t-3*a*t*t+(a-b)*t**3
    assert sp.expand(sp.integrate(p,(t,0,1)))==(a+b)/4
    path=Path(__file__).resolve().parents[1]/'tests/fixtures/neumann-fem.tsv';data=fixture()
    if '--write' in sys.argv:path.write_text(data)
    else:assert data==path.read_text()
    print(len(data.splitlines()),'exact dense/continuum cases + 3 symbolic moment identities')
