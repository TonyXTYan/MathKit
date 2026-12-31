"""Exact bounded finite complex representation and character certificates."""
from fractions import Fraction
from .finite_algebra import check_finite_group_table
def integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError('bounded integer')
    return x
def readgroup(table,e,inv):
    if not isinstance(table,(list,tuple)):raise ValueError('table')
    n=integer(len(table),1,24);e=integer(e,0,n-1)
    def row(r):
        if not isinstance(r,(list,tuple)) or len(r)!=n:raise ValueError('group row')
        return [integer(x,0,n-1) for x in r]
    t=list(map(row,table));inv=row(inv)
    if not check_finite_group_table(t,e,inv):raise ValueError('not a finite group table')
    classes=[];seen=set()
    for i in range(n):
        if i in seen:continue
        c=sorted({t[t[g][i]][inv[g]] for g in range(n)});seen.update(c);classes.append(c)
    return t,e,inv,n,classes
def readrep(M,n):
    if not isinstance(M,(list,tuple)) or len(M)!=n or not isinstance(M[0],(list,tuple)):raise ValueError('matrix count')
    d=integer(len(M[0]),1,8);R=[]
    for a in M:
        if not isinstance(a,(list,tuple)) or len(a)!=d:raise ValueError('square matrix shape')
        A=[]
        for row in a:
            if not isinstance(row,(list,tuple)) or len(row)!=d:raise ValueError('square row')
            r=[]
            for z in row:
                if not isinstance(z,(list,tuple)) or len(z)!=2:raise ValueError('complex pair')
                r.append(complex(*(integer(x,-16,16) for x in z)))
            A.append(r)
        R.append(A)
    return R,d
def inner(a,b):return sum(x.conjugate()*y for x,y in zip(a,b))
def pair(z):return [int(z.real),int(z.imag)]
def certify(g,M):
    t,e,inv,n,classes=g;R,d=readrep(M,n)
    def isid(A):return all(A[i][j]==int(i==j) for i in range(d) for j in range(d))
    if not isid(R[e]):raise ValueError('representation identity failed')
    for a in range(n):
        for b in range(n):
            for i in range(d):
                for j in range(d):
                    if sum(R[a][i][k]*R[b][k][j] for k in range(d))!=R[t[a][b]][i][j]:raise ValueError(f'representation product failed at {a},{b},{i},{j}')
    ch=[sum(A[i][i] for i in range(d)) for A in R];cc=[ch[c[0]] for c in classes]
    if any(ch[j]!=cc[i] for i,c in enumerate(classes) for j in c) or any(x.conjugate()!=ch[inv[i]] for i,x in enumerate(ch)):raise ArithmeticError('character conjugacy certificate failed')
    kernel=[i for i,A in enumerate(R) if isid(A)];self=inner(ch,ch)
    if self.imag!=0 or int(self.real)%n!=0 or self.real<n:raise ArithmeticError('integer norm certificate failed')
    return dict(dimension=d,character=list(map(pair,ch)),classCharacter=list(map(pair,cc)),kernel=kernel,faithful=len(kernel)==1,characterNorm=int(self.real)//n,irreducible=self.real==n,productEntriesChecked=n*n*d*d,scalarProducts=n*n*d*d*d,certificateValid=True)
def finite_representation(table,identity,inverses,matrices):
    g=readgroup(table,identity,inverses);return dict(certify(g,matrices),conjugacyClasses=g[4])
def finite_character_decomposition(table,identity,inverses,representations,target=None):
    g=readgroup(table,identity,inverses);t,e,inv,n,classes=g
    if not isinstance(representations,(list,tuple)) or not 1<=len(representations)<=n:raise ValueError('candidate representation count')
    reps=[certify(g,R) for R in representations];targetrep=None if target is None else certify(g,target)
    chars=[[complex(*z) for z in r['character']] for r in reps];nums=[[inner(a,b) for b in chars] for a in chars]
    ortho=all(z==n*int(i==j) for i,r in enumerate(nums) for j,z in enumerate(r));sd=sum(r['dimension']**2 for r in reps);complete=ortho and sd==n and len(reps)==len(classes)
    reg=[complex(n if i==e else 0,0) for i in range(n)]
    def reconstruct(m):return [sum(c[i]*x for c,x in zip(chars,m)) for i in range(n)]
    def multiplicity(c):
        out=[]
        for a in chars:
            z=inner(a,c)
            if z.imag!=0 or z.real<0 or int(z.real)%n:raise ArithmeticError('multiplicity certificate failed')
            out.append(int(z.real)//n)
        return out
    rm=rr=tm=tr=None
    if complete:
        rm=multiplicity(reg);rr=reconstruct(rm)
        if rm!=[r['dimension'] for r in reps] or rr!=reg:raise ArithmeticError('regular character certificate failed')
        if targetrep is not None:
            ch=[complex(*z) for z in targetrep['character']];tm=multiplicity(ch);tr=reconstruct(tm)
            if tr!=ch or sum(x*r['dimension'] for x,r in zip(tm,reps))!=targetrep['dimension']:raise ArithmeticError('target character certificate failed')
    return dict(order=n,conjugacyClasses=classes,representations=reps,innerProducts=[[[str(Fraction(x,n)) for x in pair(z)] for z in r] for r in nums],orthonormal=ortho,sumSquaredDimensions=sd,complete=complete,regularCharacter=list(map(pair,reg)),regularMultiplicities=rm,regularReconstruction=None if rr is None else list(map(pair,rr)),target=targetrep,targetMultiplicities=tm,targetReconstruction=None if tr is None else list(map(pair,tr)),certificateValid=True)
