"""Independent exact oracle: integrate physical-coordinate hats with SymPy,
assemble a full matrix and solve the free block (not flux-prefix recurrence)."""
from pathlib import Path
from random import Random
import sys
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from python.fem_poisson import poisson_fem_1d
x=sp.Symbol("x")
def oracle(mesh,force,left,right,kind,trial):
    n=len(mesh);K=sp.zeros(n);F=sp.zeros(n,1);elements=[];local=[]
    f=sum(c*x**i for i,c in enumerate(force))
    def integ(expr,a,b):
        p=sp.Poly(expr,x).integrate()
        return p.eval(b)-p.eval(a)
    for i,(a,b) in enumerate(zip(mesh,mesh[1:])):
        hats=[(b-x)/sp.Integer(b-a),(x-a)/sp.Integer(b-a)]
        ls=[integ(f*h,a,b) for h in hats]
        ke=[[integ(sp.diff(h,x)*sp.diff(g,x),a,b) for g in hats] for h in hats]
        elements.append(ke[0][0]);local.extend(ls)
        for j in range(2):
            F[i+j]+=ls[j]
            for k in range(2):K[i+j,i+k]+=ke[j][k]
    rhs=F.copy();fixed={0:sp.Integer(left)}
    if kind=="dirichlet":fixed[n-1]=sp.Integer(right)
    else:rhs[n-1]+=right
    free=[i for i in range(n) if i not in fixed]
    u=sp.zeros(n,1)
    for i,v in fixed.items():u[i]=v
    if free:
        solution=K.extract(free,free).inv()*(rhs-K*u).extract(free,[0])
        for i,v in zip(free,solution):u[i]=v
    t=sp.Matrix(trial)
    energy=lambda v:(v.T*K*v)[0]/2-(rhs.T*v)[0]
    gap=energy(t)-energy(u);variation=((t-u).T*K*(t-u))[0]/2
    assert gap==variation and gap>=0 and all((K*u-rhs)[i]==0 for i in free)
    cols=[elements,local,[K[i,i] for i in range(n)],[K[i,i+1] for i in range(n-1)],list(F),list(u),
          [(u[i+1]-u[i])/(mesh[i+1]-mesh[i]) for i in range(n-1)],list(K*u-rhs),[energy(u)],
          [energy(t)],[gap],[variation],list(K*t-rhs)]
    return [','.join(map(str,z)) for z in cols]
def cases():
    yield [0,1],[0,0,0],0,1,"dirichlet",[0,1]
    yield [0,2],[1,0,0],0,0,"flux",[0,0]
    yield [-8,8],[8,-8,8],-16,16,"dirichlet",[-16,16]
    yield list(range(-8,9)),[8,8,8],16,-16,"flux",[16]+[-16]*16
    yield [-3,-1,0,2,8],[-1,1,2],1,-2,"dirichlet",[1,-2,5,6,-2]
    rng=Random(12249)
    for i in range(60):
        m=sorted(rng.sample(range(-8,9),rng.randrange(2,18)))
        f=[rng.randrange(-8,9) for _ in range(3)];l,r=[rng.randrange(-16,17) for _ in range(2)]
        k=("dirichlet","flux")[i%2];t=[l]+[rng.randrange(-16,17) for _ in m[1:]]
        if k=="dirichlet":t[-1]=r
        yield m,f,l,r,k,t
def flatten(a):
    t=a["trial"]
    groups=[a["elementStiffness"],[v for r in a["elementLoads"] for v in r],a["stiffnessDiagonal"],a["stiffnessOffDiagonal"],a["loads"],a["values"],a["slopes"],a["weakResidual"],[a["energy"]],[t["energy"]],[t["gap"]],[t["variationEnergy"]],t["weakResidual"]]
    return [','.join(r) for r in groups]
def main():
    lines=[]
    for m,f,l,r,k,t in cases():
        expected=oracle(m,f,l,r,k,t)
        assert flatten(poisson_fem_1d(m,f,l,r,k,t))==expected
        lines.append('|'.join([k,','.join(map(str,m)),','.join(map(str,f)),str(l),str(r),','.join(map(str,t)),*expected]))
    content='\n'.join(lines)+'\n';path=ROOT/'tests/fixtures/fem-poisson.tsv'
    if sys.argv[1:]==['--write']:path.write_text(content)
    else:assert path.read_text()==content
    print(len(lines),"independent exact FEM assembly/weak residual/energy cases")
if __name__=="__main__":main()
