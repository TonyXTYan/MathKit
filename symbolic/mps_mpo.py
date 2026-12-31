"""Independent Gaussian-integer bond-path oracle and SymPy dense products."""
import pathlib,sys,random,itertools,math
from sympy import Matrix,I,conjugate,expand
ROOT=pathlib.Path(__file__).resolve().parents[1]/"tests/fixtures"
def pairs(z):z=expand(z);return [int(z.as_real_imag()[0]),int(z.as_real_imag()[1])]
def zz(z):return z[0]+I*z[1]
def path(chain,p,word):
    answer=0
    for bonds in itertools.product(*(range(s[1]) for s in chain[:-1])):
        inds=(0,)+bonds+(0,);term=1
        for j,(l,r,x) in enumerate(chain):term*=zz(x[(inds[j]*p+word[j])*r+inds[j+1]])
        answer+=term
    return expand(answer)
def encode(chain):return ";".join(",".join(map(str,[l,r]+[x for z in vals for x in z])) for l,r,vals in chain)
def flat(z):
    if isinstance(z,(tuple,list)):return ",".join(flat(x) for x in z)
    return str(z)
def line(m,o):
    n=len(m);d=2**n;words=list(itertools.product(range(2),repeat=n))
    psi=Matrix([path(m,2,w) for w in words]);O=Matrix([[path(o,4,tuple(2*a+b for a,b in zip(p,q))) for q in words] for p in words])
    out=(O*psi).applyfunc(expand);ns=int(expand((psi.conjugate().T*psi)[0]));e=pairs((psi.conjugate().T*out)[0]);herm=O==O.conjugate().T
    applied=[]
    for (ml,mr,mv),(ol,orr,ov) in zip(m,o):
        l=ml*ol;r=mr*orr
        vals=[]
        for a,x,b in itertools.product(range(l),range(2),range(r)):
            vals.append(pairs(sum(zz(ov[(a//ml*4+2*x+y)*orr+b//mr])*zz(mv[(a%ml*2+y)*mr+b%mr]) for y in range(2))))
        applied.append([l,r,vals])
    pa=[pairs(z) for z in psi];status="zero-state" if not ns else "parent-component-cap" if max(abs(v) for z in pa for v in z)>16 else "available"
    sch="null"
    if status=="available":
        A=Matrix(2,d//2,list(psi));gram=(A*A.conjugate().T).applyfunc(expand);det=int(expand(gram.det()));sch=flat([1 if det==0 else 2,ns,det])
    rat="null" if not ns else flat([[v//math.gcd(v,ns),ns//math.gcd(v,ns)] for v in e])
    count=lambda c:sum(l*r for l,r,_ in c)
    vals=[encode(m),encode(o),flat(pa),flat([pairs(z) for z in O]),encode(applied),flat([pairs(z) for z in out]),str(ns),flat(e),rat,str(int(herm)),status,sch,flat([d*count(m),d*d*count(o),4*count(applied),d*count(applied),d*d,d])]
    return "\t".join(vals)
def examples():
    rng=random.Random(194)
    def site(l,r,p,values):return [l,r,[[a,b] for a,b in values]]
    def randomchain(n,p):
        bonds=[1]+[rng.randint(1,2) for _ in range(n-1)]+[1]
        return [site(l,r,p,[(rng.randint(-2,2),rng.randint(-2,2)) for _ in range(l*p*r)]) for l,r in zip(bonds,bonds[1:])]
    i=site(1,1,4,[(1,0),(0,0),(0,0),(1,0)])
    z=site(1,1,2,[(0,0),(0,0)]);x=site(1,1,2,[(1,0),(0,0)])
    def ghz(n):return [site(1,2,2,[(1,0),(0,0),(0,0),(1,0)])]+[site(2,2,2,[(1,0),(0,0),(0,0),(0,0),(0,0),(0,0),(0,0),(1,0)])]*(n-2)+[site(2,1,2,[(1,0),(0,0),(0,0),(1,0)])]
    cases=[([x,x],[i,i]),([z,x],[i,i]),(ghz(2),[i]*2),(ghz(3),[i]*3),(ghz(4),[i]*4)]
    # W state: 0 bonds remember not yet set; 1 means exactly one excitation.
    w=[site(1,2,2,[(1,0),(0,0),(0,0),(1,0)]),site(2,2,2,[(1,0),(0,0),(0,0),(1,0),(0,0),(1,0),(0,0),(0,0)]),site(2,1,2,[(0,0),(1,0),(1,0),(0,0)])]
    cases.append((w,[i]*3))
    for n in (2,3,4):
        for _ in range(5):cases.append((randomchain(n,2),randomchain(n,4)))
    maxm=[site(1,2,2,[(2,2)]*4)]+[site(2,2,2,[(2,2)]*8)]*2+[site(2,1,2,[(2,2)]*4)]
    maxo=[site(1,2,4,[(2,2)]*8)]+[site(2,2,4,[(2,2)]*16)]*2+[site(2,1,4,[(2,2)]*8)]
    cases.append((maxm,maxo))
    return cases
if __name__=="__main__":
    cases=examples()
    for n in (2,3,4):
        data="\n".join(line(m,o) for m,o in cases if len(m)==n)+"\n";p=ROOT/f"mps-mpo-{n}.tsv"
        if "--write" in sys.argv:p.write_text(data)
        else:assert p.read_text()==data
    print(f"{len(cases)} independent exact SymPy MPS/MPO path and dense references")
