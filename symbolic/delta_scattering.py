"""Independent exact SymPy point-interaction matching and resolvent oracle."""
import sys,random
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.delta_scattering import delta_scattering,delta_pole
def symbolic_reference():
    k=sp.Symbol('k',positive=True);g=sp.Symbol('g',real=True)
    r,t,A,B,C,D=sp.symbols('r t A B C D')
    # Independent solution of continuity and derivative jump at x=0.
    rt=sp.solve([1+r-t,sp.I*k*(t-1+r)-g*t],(r,t))
    rv,tv=rt[r],rt[t]
    out=sp.solve([A+B-C-D,sp.I*k*(C-D-A+B)-g*(A+B)],(C,D))
    M=sp.Matrix([out[C],out[D]]).jacobian([A,B])
    S=sp.Matrix([[rv,tv],[tv,rv]])
    J=sp.diag(1,-1)
    assert sp.simplify(S.conjugate().T*S-sp.eye(2))==sp.zeros(2)
    assert sp.simplify(M.conjugate().T*J*M-J)==sp.zeros(2)
    assert sp.simplify(M.det())==1
    assert sp.simplify(rv*sp.conjugate(rv)+tv*sp.conjugate(tv))==1
    G0=1/(2*sp.I*k)
    correction=sp.simplify(g*G0**2/(1-g*G0))
    G=sp.simplify(G0+correction)
    assert sp.simplify(2*sp.I*k*correction-g*G)==0
    assert sp.simplify((2*sp.I*k-g)*G)==1
    # Bound-state sign and analytic pole are separate from positive-k domain.
    kap=sp.Symbol('kap',positive=True)
    assert sp.simplify((2*sp.I*k-g).subs({k:sp.I*kap,g:-2*kap}))==0
    assert sp.simplify(sp.integrate(kap*sp.exp(-2*kap*sp.Symbol('x',positive=True)),(sp.Symbol('x',positive=True),0,sp.oo))*2)==1
    q=sp.Symbol('q',real=True,nonzero=True);z=sp.Symbol('z')
    assert sp.residue(1/(2*sp.I*z-q),z,-sp.I*q/2)==-sp.I/2
    assert sp.simplify((2*sp.I*z/(2*sp.I*z-q)).subs(q,0))==1
    return k,g,rv,tv,M,G0,G,correction

def encode(z,d):
    z=sp.expand_complex(z)
    a,b=sp.simplify(sp.re(z)*d),sp.simplify(sp.im(z)*d)
    assert a.is_Integer and b.is_Integer
    return [int(a),int(b),int(d)]

def expected(K,G,scale,ref):
    k,g,rv,tv,M,G0,go,corr=ref
    sub={k:sp.Rational(K,scale),g:sp.Rational(G,scale)}
    h=2*K;d=h*h+G*G
    r=encode(rv.subs(sub),d);t=encode(tv.subs(sub),d)
    mat=[[encode(M[i,j].subs(sub),h) for j in range(2)] for i in range(2)]
    rpow=sp.simplify((rv*sp.conjugate(rv)).subs(sub)*d)
    tpow=sp.simplify((tv*sp.conjugate(tv)).subs(sub)*d)
    p=None if G==0 else dict(poleImag=[-G,2*scale],bound=G<0,boundEnergy=[-G*G,4*scale*scale] if G<0 else None,boundNormSquared=[-G,2*scale] if G<0 else None)
    return dict(reflection=r,transmission=t,scattering=[[r,t],[t,r]],transfer=mat,
                flux=[int(rpow),int(tpow),d],greenFree=encode(G0.subs(sub),h),
                greenOrigin=encode(go.subs(sub),d),greenCorrection=encode(corr.subs(sub),h*d),pole=p)
def serialize(k,g,s,r):
    arr=lambda v:','.join(map(str,v))
    return '|'.join([str(k),str(g),str(s),arr(r['reflection']),arr(r['transmission']),arr(sum(sum(r['transfer'],[]),[])),arr(r['flux']),arr(r['greenFree']),arr(r['greenOrigin']),arr(r['greenCorrection']),
        'none' if r['pole'] is None else arr(r['pole']['poleImag'])+(';' + arr(r['pole']['boundEnergy'])+';'+arr(r['pole']['boundNormSquared']) if r['pole']['bound'] else '')])
def main():
    ref=symbolic_reference()
    rng=random.Random(139)
    cases=[(k,g,s) for k in (1,2,19,10000) for g in (-10000,-41,-1,0,1,41,10000) for s in (1,3,10000)]
    cases += [(rng.randint(1,10000),rng.randint(-10000,10000),rng.randint(1,10000)) for _ in range(160)]
    lines=[]
    for i,(k,g,s) in enumerate(cases):
        want=expected(k,g,s,ref);got=delta_scattering(k,g,s)
        assert got==want,(k,g,s,got,want)
        assert delta_pole(g,s)==want['pole']
        if i<84 or i%3==0:lines.append(serialize(k,g,s,want))
    print(f'Exact SymPy {len(cases)} cases, {len(lines)} portable fixtures; symbolic continuity/jump, S unitarity, M flux and determinant, Green jump, pole residue and L2 norm')
    if '--write' in sys.argv: Path('tests/fixtures/delta-scattering.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
