"""Independent exact symbolic cost/Hessian/gradient and Riccati certificate oracle."""
import random,pathlib,sys
import sympy as s
PTH=pathlib.Path(__file__).resolve().parents[1]/"tests/fixtures/scalar-lqr.tsv"
def fields(a,b,q,qt,r,x0,u):
    n=len(u);z=s.symbols("z:"+str(n));xs=[s.Integer(x0)]
    for v in z:xs.append(s.expand(a*xs[-1]+b*v))
    cost=s.expand((sum(q*xs[i]**2+r*z[i]**2 for i in range(n))+qt*xs[-1]**2)/2)
    grad=s.Matrix([s.diff(cost,v) for v in z]);H=s.hessian(cost,z);g=grad.subs(dict.fromkeys(z,0))
    opt=-H.inv()*g;sub=dict(zip(z,opt));cand=dict(zip(z,u));oc=cost.subs(sub);cc=cost.subs(cand)
    P=[];D=[];K=[]
    x=s.Symbol("x")
    for i in range(n+1):
        zz=z[i:];xx=x
        obj=0
        for v in zz:
            obj+=q*xx**2+r*v**2;xx=a*xx+b*v
        obj=s.expand((obj+qt*xx**2)/2)
        if zz:
            hh=s.hessian(obj,zz);gg=s.Matrix([s.diff(obj,v) for v in zz]).subs(dict.fromkeys(zz,0));oo=-hh.inv()*gg
            P.append(s.expand(2*obj.subs(dict(zip(zz,oo)))).coeff(x,2))
            K.append(-s.expand(oo[0]).coeff(x))
            D.append(hh[0,0] if len(zz)==1 else (hh[0,0]-(hh[0,1:]*hh[1:,1:].inv()*hh[1:,0])[0]))
        else:P.append(s.Integer(qt))
    xc=[v.subs(cand) for v in xs]
    lam=[]
    for i in range(n+1):
        xx=x;obj=0
        for v in u[i:]:obj+=q*xx**2+r*v*v;xx=a*xx+b*v
        lam.append(s.diff((obj+qt*xx**2)/2,x).subs(x,xc[i]))
    bell=[s.expand(D[i]*(u[i]+K[i]*xc[i])**2/2) for i in range(n)]
    return [n,list(H),list(g),P,D,K,list(opt),[v.subs(sub) for v in xs],xc,lam,list(grad.subs(cand)),oc,cc,cc-oc,bell,((s.Matrix(u)-opt).T*H*(s.Matrix(u)-opt))[0]/2]
def enc(v):
    if isinstance(v,list):return ",".join(enc(x) for x in v)
    x=s.Rational(v)
    return f"{x.p}/{x.q}"
def line(args):
    return "\t".join([",".join(map(str,args[:6])),",".join(map(str,args[6]))]+[enc(x) for x in fields(*args)])
def generated():
    rng=random.Random(193)
    cases=[[1,1,1,2,1,3,[0,0,0]],[0,0,0,1,1,0,[0]],[-2,2,4,4,4,1,[8,-8,8,-8]],[2,0,0,4,1,-8,[1,2,3,4]]]
    for n in range(1,5):
        for _ in range(25):cases.append([rng.choice([-2,-1,0,1,2]),rng.choice([-2,-1,0,1,2]),rng.randrange(5),rng.randrange(1,5),rng.randrange(1,5),rng.randrange(-2,3),[rng.randrange(-8,9) for _ in range(n)]])
    return "\n".join(line(x) for x in cases)+"\n"
if __name__=="__main__":
    value=generated()
    if "--write" in sys.argv:PTH.write_text(value)
    else:assert PTH.read_text()==value
    print("104 independent symbolic LQR Hessian, stationary, direct cost and gradient fixtures")
