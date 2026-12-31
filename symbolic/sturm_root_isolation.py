"""Independent exact SymPy Sturm, closed-root and dyadic subdivision reference."""
import random,sys
from pathlib import Path
import sympy as s
x=s.symbols("x")
def csv(a):return ",".join(map(str,a))
def coeffs(p):return list(reversed(p.all_coeffs()))
def rp(q):return f"{q.p}/{q.q}"
def reference(c):
    p=s.Poly.from_list(c[::-1],x,domain=s.ZZ);sf=p.sqf_part();g=s.gcd(p,p.diff()).primitive()[1]
    chain=[s.Poly(z,x,domain=s.QQ).clear_denoms()[1].primitive()[1] for z in sf.sturm()]
    return p,sf,g,chain
def count(sf,chain,l,r):
    def sign(p,t,side):
        k=0
        while p.eval(t)==0:p=p.diff();k+=1
        return int(s.sign(p.eval(t)))*(-1 if side<0 and k%2 else 1)
    ls=[sign(p,l,1) for p in chain];rs=[sign(p,r,-1) for p in chain]
    lv=sum(a!=b for a,b in zip(ls,ls[1:]));rv=sum(a!=b for a,b in zip(rs,rs[1:]))
    lf=int(sf.eval(l)==0);rf=int(sf.eval(r)==0);cl=int(sf.count_roots(l,r));op=cl-lf-rf
    assert op==lv-rv
    return ls,rs,lv,rv,op,lf,rf,cl
def generate():
    rng=random.Random(1935);polys=[[1],[0,1],[1,-2,1],[-1,0,1],[1,-1000,1000],[0,-1,1000],[-4,0,4],[4,0,-4,0,1],[-1,0,0,0,1],[0,0,0,1],[1,0,0,0,1]]
    for _ in range(55):
        p=s.Integer(1)
        for j in range(rng.randrange(1,5)):
            if s.degree(p,x)>=4:break
            p*=rng.choice([x-rng.randint(-3,3),rng.randint(1,3)*x-rng.randint(-3,3),x*x-rng.randint(1,5)]) if s.degree(p,x)<=2 else x-rng.randint(-2,2)
        c=coeffs(s.Poly(p,x))
        if max(map(abs,c))<=1000:polys.append(c)
    rows=[]
    for c in polys:
        p,sf,g,chain=reference(c)
        # SymPy's constant chain includes exactly [1].
        metadata=[csv(coeffs(sf)),csv(coeffs(g)),";".join(csv(coeffs(z)) for z in chain)]
        for l,r in [(s.Rational(-4),s.Rational(4)),(s.Rational(-1,2),s.Rational(1,3)),(s.Rational(0),s.Rational(1))]:
            z=count(sf,chain,l,r);rows.append("|".join(["c",csv(c),rp(l),rp(r),*metadata,csv(z[0]),csv(z[1]),csv(z[2:])]))
        l,r=s.Rational(-4),s.Rational(4);depth=1+rng.randrange(5);pts=[];iv=[]
        def isroot(t):return sf.eval(t)==0
        def point(t):
            a=p;k=0
            while a.eval(t)==0:a=a.diff();k+=1
            pts.append(f"{rp(t)}:{k}")
        def visit(a,b,k):
            op=int(sf.count_roots(a,b))-int(isroot(a))-int(isroot(b))
            if not op:return
            if k==depth:iv.append(f"{rp(a)}:{rp(b)}:{op}");return
            m=(a+b)/2;visit(a,m,k+1)
            if isroot(m):point(m)
            visit(m,b,k+1)
        if isroot(l):point(l)
        visit(l,r,0)
        if isroot(r):point(r)
        rows.append("|".join(["i",csv(c),str(l),str(r),str(depth),str(sf.count_roots(l,r)),";".join(pts),";".join(iv)]))
    return "\n".join(rows)+"\n"
if __name__=="__main__":
    path=Path(__file__).resolve().parents[1]/"tests/fixtures/sturm-root-isolation.tsv";data=generate()
    if "--write" in sys.argv:path.write_text(data)
    else:assert path.read_text()==data
    print(f"{len(data.splitlines())} exact independent SymPy fixtures")
