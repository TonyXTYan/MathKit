"""Independent SymPy differentiation, parameterised boundaries and tensor integrals."""
from pathlib import Path
from random import Random
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
def encode_terms(p):return [len(p),*[v for t in p for v in t]]
def encode_field(f):return [v for p in f for v in encode_terms(p)]
def line(k,args,values):return "|".join([k,",".join(map(str,args)),",".join(map(str,values))])
def variables(n):return s.symbols("x:"+str(n))
def expression(p,x):return s.expand(sum(t[0]*s.prod(v**e for v,e in zip(x,t[1:])) for t in p))
def integral(f,x,lo,hi,axes=None):
    axes=range(len(x)) if axes is None else axes
    return s.integrate(f,*[(x[i],lo[i],hi[i]) for i in axes])
def jet(p,point):
    n=len(point);x=variables(n);f=expression(p,x);subs=dict(zip(x,point))
    g=[s.diff(f,v) for v in x];h=s.hessian(f,x)
    return line("jet",[n,*point,*encode_terms(p)],[f.subs(subs),*[v.subs(subs) for v in g],*[v.subs(subs) for v in h]])
def direction(p,point,d):
    n=len(point);x=variables(n);f=expression(p,x);t=s.symbols("t")
    comp=f.subs(dict(zip(x,[a+t*b for a,b in zip(point,d)])),simultaneous=True)
    derivative=s.diff(comp,t).subs(t,0)
    return line("direction",[n,*point,*d,*encode_terms(p)],[derivative,comp.subs(t,0)+derivative])
def fieldjet(f,point):
    n=len(point);x=variables(n);F=s.Matrix([expression(p,x) for p in f]);J=F.jacobian(x);v=dict(zip(x,point))
    curl=[J[1,0]-J[0,1]] if n==2 else [J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]]
    return line("field",[n,*point,*encode_field(f)],[*F.subs(v),*J.subs(v),s.trace(J).subs(v),*[c.subs(v) for c in curl],J.det().subs(v)])
def scalar_integral(p,lo,hi):
    n=len(lo);x=variables(n);f=expression(p,x)
    return line("integral",[n,*lo,*hi,*encode_terms(p)],[integral(f,x,lo,hi)])
def boundary(f,x,lo,hi,i,j,o):
    """Independently integrate F(r(t)) dot r'(t) and planar outward normal."""
    t=s.symbols("t");p=[s.Matrix(lo),s.Matrix(lo),s.Matrix(lo),s.Matrix(lo)]
    p[1][i]=hi[i];p[2][i]=hi[i];p[2][j]=hi[j];p[3][j]=hi[j]
    circ=[];flux=[]
    for a,b in zip(p,p[1:]+p[:1]):
        d=b-a;sub=dict(zip(x,a+t*d));v=f.subs(sub,simultaneous=True)
        circ.append(o*s.integrate(v.dot(d),(t,0,1)))
        flux.append(o*s.integrate(v[i]*d[j]-v[j]*d[i],(t,0,1)))
    return circ,flux
def rect(f,lo,hi,o):
    x=variables(2);F=s.Matrix([expression(p,x) for p in f]);circ,flux=boundary(F,x,lo,hi,0,1,o)
    J=F.jacobian(x);ci=o*integral(J[1,0]-J[0,1],x,lo,hi);di=o*integral(s.trace(J),x,lo,hi)
    assert s.simplify(sum(circ)-ci)==0 and s.simplify(sum(flux)-di)==0
    return line("rect",[*lo,*hi,o,*encode_field(f)],[sum(circ),ci,*circ,sum(flux),di,*flux])
def box(f,lo,hi,o):
    x=variables(3);F=s.Matrix([expression(p,x) for p in f]);flux=[]
    for i in range(3):
        for at,sg in ((lo[i],-1),(hi[i],1)):
            flux.append(o*sg*integral(F[i].subs(x[i],at),x,lo,hi,[j for j in range(3) if i!=j]))
    di=o*integral(s.trace(F.jacobian(x)),x,lo,hi);assert s.simplify(sum(flux)-di)==0
    return line("box",[*lo,*hi,o,*encode_field(f)],[sum(flux),di,*flux])
def stokes(f,k,fixed,a,b,o):
    x=variables(3);F=s.Matrix([expression(p,x) for p in f]);i=(k+1)%3;j=(k+2)%3
    lo=[fixed]*3;hi=lo.copy();lo[i],lo[j]=a;hi[i],hi[j]=b
    circ,_=boundary(F,x,lo,hi,i,j,o);J=F.jacobian(x)
    ci=o*integral((J[j,i]-J[i,j]).subs(x[k],fixed),x,lo,hi,[i,j])
    assert s.simplify(sum(circ)-ci)==0
    return line("stokes",[k,fixed,*a,*b,o,*encode_field(f)],[sum(circ),ci,*circ])
def random_poly(rng,n):
    out=[]
    for _ in range(5):
        total=rng.randrange(5);e=[0]*n
        for _ in range(total):e[rng.randrange(n)]+=1
        out.append([rng.randint(-7,7),*e])
    return out
def corpus():
    p2=[[3,2,0],[-4,1,1],[2,0,3],[1,0,0],[7,1,1]]
    p3=[[2,1,1,2],[-3,0,2,1],[5,3,0,0],[-2,0,0,0]]
    rot=[[[ -1,0,1]],[[1,1,0]]]
    rad=[[[1,1,0]],[[1,0,1]]]
    f3=[[[2,1,0,1],[1,0,2,0]],[[-3,0,1,1],[2,1,0,0]],[[4,0,0,3],[2,1,1,0]]]
    out=[jet(p2,[2,-3]),jet(p3,[-1,2,0]),jet([], [0,0]),jet([[7,0,0]],[-3,2]),jet([[1,4,0]], [0,1]),
         direction(p2,[2,-3],[3,4]),direction(p3,[-1,2,0],[2,0,-1]),direction([], [1,2],[3,-4]),
         fieldjet(rot,[2,3]),fieldjet(rad,[2,3]),fieldjet(f3,[1,-2,3]),fieldjet([[],[],[]],[0,0,0]),
         scalar_integral(p2,[-2,-1],[3,4]),scalar_integral(p3,[-1,-2,0],[2,1,3]),scalar_integral([],[-1,-1],[1,1]),
         scalar_integral([[1,4,0]],[0,0],[1,1]),rect(rot,[-2,-1],[3,4],1),rect(rot,[-2,-1],[3,4],-1),
         rect(rad,[-2,-1],[3,4],1),rect([[[2,0,0]],[[3,0,0]]],[-2,-1],[3,4],1),
         rect([p2,[[2,3,1],[-3,0,4],[1,0,0]]],[-2,-1],[3,4],1),
         box(f3,[-1,-2,0],[2,1,3],1),box(f3,[-1,-2,0],[2,1,3],-1),
         box([[[1,1,0,0]],[[1,0,1,0]],[[1,0,0,1]]],[-1,-1,-1],[1,1,1],1),
         box([[],[],[]],[-1,-1,-1],[1,1,1],1)]
    for k in range(3):
        out.extend([stokes(f3,k,-2,[-1,-3],[3,2],1),stokes(f3,k,-2,[-1,-3],[3,2],-1)])
    rng=Random(812)
    for n in (2,3):
        for _ in range(4):
            p=random_poly(rng,n);point=[rng.randint(-3,3) for j in range(n)]
            out.extend([jet(p,point),direction(p,point,[rng.randint(-2,2) for j in range(n)])])
            f=[random_poly(rng,n) for _ in range(n)];out.append(fieldjet(f,point))
            lo=[rng.randint(-4,-1) for j in range(n)];hi=[rng.randint(1,4) for j in range(n)]
            out.append(rect(f,lo,hi,1) if n==2 else box(f,lo,hi,1))
    # Largest diagonal derivative case exercises the i128 determinant bound.
    maxfield=[[[1000,*[4 if i==j else 0 for j in range(3)]]]*64 for i in range(3)]
    out.append(fieldjet(maxfield,[100,100,100]))
    out.append(box(maxfield,[-100,-100,-100],[100,100,100],1))
    return "\n".join(out)+"\n"
def main():
    output=corpus();assert (ROOT/"tests/analysis/fields-fixtures.txt").read_text()==output
    print(f"SymPy: {len(output.splitlines())} independent exact field fixtures")
if __name__=="__main__":main()
