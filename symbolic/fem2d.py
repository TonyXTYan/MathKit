"""Independent exact rational triangle assembly + SciPy sparse solve, read-only default."""
from pathlib import Path
from fractions import Fraction as F
import argparse,math,random
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
def reference(nx,ny,lx,ly,tensor,source,bc,diag,exact=False):
    Lx,Ly=F(lx),F(ly);n=(nx+1)*(ny+1);nodes=[(i*Lx/nx,j*Ly/ny) for j in range(ny+1) for i in range(nx+1)];free=[j*(nx+1)+i for j in range(1,ny) for i in range(1,nx)]
    a,b,c=map(F,tensor);f=list(map(F,source));K=[[F(0)]*n for _ in range(n)];B=[F(0)]*n;first_k=first_b=None;tri=[]
    for j in range(ny):
        for i in range(nx):
            p=j*(nx+1)+i;q=p+1;r=p+nx+1;s=r+1;flip=diag==1 or diag==2 and (i+j)%2==1
            for ids in ([(p,q,r),(q,s,r)] if flip else [(p,q,s),(p,s,r)]):
                tri.append(ids);(x0,y0),(x1,y1),(x2,y2)=[nodes[k] for k in ids]
                dx1,dy1=x1-x0,y1-y0;dx2,dy2=x2-x0,y2-y0;det=dx1*dy2-dy1*dx2;area=det/2
                assert area>0
                # Solve barycentric basis via inverse of physical-coordinate affine map.
                G=[(-(dy2-dy1)/det,-(dx1-dx2)/det),(dy2/det,-dx2/det),(-dy1/det,dx1/det)]
                ke=[[area*(a*x*z+b*(x*w+y*z)+c*y*w) for z,w in G] for x,y in G]
                be=[area*(2*f[k]+sum(f[v] for v in ids if v!=k))/12 for k in ids]
                if first_k is None:first_k=ke;first_b=be
                for u,k in enumerate(ids):
                    B[k]+=be[u]
                    for v,l in enumerate(ids):K[k][l]+=ke[u][v]
    # Exact affine patch lift; homogeneous stiffness contribution removed from solve.
    lift=[F(bc[0])+F(bc[1])*x/Lx+F(bc[2])*y/Ly for x,y in nodes]
    AA=[[K[i][j] for j in free] for i in free];bb=[B[i] for i in free]
    af=np.array(AA,dtype=float);bf=np.array(bb,dtype=float);w0=spsolve(csr_matrix(af),bf)
    if exact:
        mat=sp.Matrix(AA);rhs=sp.Matrix(bb);w=[F(v) for v in mat.inv()*rhs]
        assert np.allclose(w0,np.array(w,dtype=float),rtol=5e-12,atol=5e-12*max(abs(w0),default=0))
    else:w=[F(float(v)) for v in w0]
    corr=[F(0)]*n
    for i,v in zip(free,w):corr[i]=v
    u=[v+w for v,w in zip(lift,corr)];r=[sum(v*w for v,w in zip(row,u))-b for row,b in zip(K,B)]
    elastic=sum(v*sum(k*w for k,w in zip(row,u)) for v,row in zip(u,K))/2
    ext=sum(v*b for v,b in zip(u,B));variation=sum(v*sum(k*w for k,w in zip(row,corr)) for v,row in zip(corr,K))/2;work=sum(v*b for v,b in zip(corr,B))
    return dict(nodes=nodes,free=free,K=K,load=B,localK=first_k,localLoad=first_b,values=u,correction=corr,residual=r,energy=elastic-ext,elasticEnergy=elastic,externalWork=ext,variationEnergy=variation,work=work)
def cases():
    rng=random.Random(123908)
    for d in range(3):
        for nx,ny in [(2,2),(2,3),(3,2),(3,3),(4,3),(5,4),(6,6),(8,5),(10,10)]:
            for kind in range(2):
                lx=rng.choice([.25,.75,1.,1.25,2.,4.]);ly=rng.choice([.25,.75,1.,1.25,2.,4.]);a=rng.choice([.25,1.,2.,8.]);c=rng.choice([.25,1.,2.,8.]);b=rng.choice([-.5,0.,.5])*min(a,c);scale=rng.choice([1.,1e-80,1e80])
                n=(nx+1)*(ny+1);source=[scale*((i%(nx+1))/nx-2*(i//(nx+1))/ny+.25) for i in range(n)] if kind==0 else [scale*rng.randrange(-5,6) for _ in range(n)]
                bc=[scale*float(rng.randrange(-3,4)) for _ in range(3)]
                yield nx,ny,lx,ly,[a,b,c],source,bc,d,nx<=3 and ny<=3
    for d in range(3):
        nx=4;ny=3;yield nx,ny,1.,2.,[2.,-.5,1.],[0.]*((nx+1)*(ny+1)),[1.5,-2.,.25],d,True
    for d in range(3):
        for n in [2,4,6,8,10]:
            source=[2*math.pi**2*math.sin(math.pi*i/n)*math.sin(math.pi*j/n) for j in range(n+1) for i in range(n+1)];yield n,n,1.,1.,[1.,0.,1.],source,[0.,0.,0.],d,n==2
def csv(v):return ','.join(format(float(x),'.17g') for x in v)
def rows():
    for nx,ny,lx,ly,t,src,bc,d,exact in cases():
        r=reference(nx,ny,lx,ly,t,src,bc,d,exact)
        yield '|'.join([str(nx),str(ny),repr(lx),repr(ly),str(d),csv(t),csv(src),csv(bc),csv(r['load']),csv(r['values']),csv(r['correction']),csv(r['residual']),csv(r['K'][i][i] for i in range(len(src))),csv(x for rr in r['localK'] for x in rr),csv(r['localLoad']),csv(r[k] for k in ['energy','elasticEnergy','externalWork','variationEnergy','work'])])
def exact_identity():
    x,y,h,k=sp.symbols('x y h k',positive=True)
    phi=[1-x/h-y/k,x/h,y/k]
    M=sp.Matrix(3,3,lambda i,j:sp.integrate(sp.integrate(phi[i]*phi[j],(y,0,k*(1-x/h))),(x,0,h)))
    assert sp.simplify(M-h*k/24*sp.Matrix([[2,1,1],[1,2,1],[1,1,2]]))==sp.zeros(3)
    assert sp.expand(sum(phi))==1
    assert sp.simplify(sp.Matrix([[sp.diff(p,x),sp.diff(p,y)] for p in phi]).T*sp.ones(3,1))==sp.zeros(2,1)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();exact_identity();r=list(rows());groups=[];cur=[]
    for row in r:
        if cur and sum(len(v)+1 for v in cur)+len(row)>19000:groups.append(cur);cur=[]
        cur.append(row)
    if cur:groups.append(cur)
    for i,g in enumerate(groups,1):
        p=ROOT/'tests'/'fixtures'/f'fem2d-{i:02}.tsv';data='\n'.join(g)+'\n'
        if args.write:p.write_text(data)
        else:assert p.read_text()==data,p
    assert len(list((ROOT/'tests'/'fixtures').glob('fem2d-*.tsv')))==len(groups)
    print(f'{len(r)} reference cases, {len(groups)} fixture files; exact physical triangle + assembled SPD reference and three symbolic identities')
if __name__=='__main__':main()
