"""Independent exact permutation-matrix determinant and wedge oracle."""
import itertools,random,sys
from pathlib import Path
import sympy as s
def csv(seq):return ','.join(map(str,seq))
def blades(d):return [tuple(i for i in range(d) if (m>>i)&1) for m in range(1<<d)]
def psign(word):
    n=len(word)
    if len(set(word))!=n:return 0
    return int(s.Matrix([[int(word[j]==i) for j in range(n)]for i in range(n)]).det())
def ref(sig,o,k,a,b):
    d=len(sig);bs=blades(d);full=tuple(range(d));star=[0]*len(bs);basis=[]
    for m,I in enumerate(bs):
        if len(I)!=k:continue
        J=tuple(i for i in full if i not in I);j=bs.index(J);metric=int(s.prod(sig[i] for i in I));z=o*metric*psign(I+J);star[j]=a[m]*z;basis.append((m,j,z,metric))
    square=[0]*len(bs)
    for m,J in enumerate(bs):
        if len(J)!=d-k:continue
        I=tuple(i for i in full if i not in J);i=bs.index(I);metric=int(s.prod(sig[j] for j in J));square[i]=star[m]*o*metric*psign(J+I)
    sign=(-1)**(k*(d-k)+sum(v<0 for v in sig));assert square==[sign*x for x in a]
    right=[0]*len(bs)
    for m,j,z,_ in basis:right[j]=b[m]*z
    top=sum(a[m]*right[j]*psign(I+J) for m,I in enumerate(bs) for j,J in enumerate(bs) if len(I)+len(J)==d and len(set(I+J))==d)
    metric=sum(a[m]*b[m]*g for m,_,_,g in basis);assert top==o*metric
    return star,square,sign,metric,top,basis
def generate():
    rng=random.Random(180);rows=[]
    for d in range(1,5):
        bs=blades(d)
        for sig in itertools.product([-1,1],repeat=d):
            for o in (-1,1):
                for k in range(d+1):
                    a=[rng.randint(-16,16) if len(I)==k else 0 for I in bs];b=[rng.randint(-16,16) if len(I)==k else 0 for I in bs]
                    star,square,sign,metric,top,basis=ref(sig,o,k,a,b)
                    rows.append('|'.join(['s',csv(sig),str(o),str(k),csv(a),csv(b),csv(star),csv(square),str(sign),str(metric),str(top),';'.join(csv(z) for z in basis)]))
    for o in (-1,1):
        for j in range(32):
            a=[rng.randint(-16,16) if len(I)==2 else 0 for I in blades(4)];star,*_=ref([1]*4,o,2,a,a)
            p=[x+y for x,y in zip(a,star)];m=[x-y for x,y in zip(a,star)]
            norm=sum(x*x for x in a);pn=sum(x*x for x in p);mn=sum(x*x for x in m)
            assert sum(x*y for x,y in zip(p,m))==0 and pn+mn==4*norm
            rows.append('|'.join(['p',str(o),csv(a),csv(star),csv(p),csv(m),str(norm),str(pn),str(mn)]))
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/exact-hodge-star.tsv';data=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} independent exact determinant/wedge and projection fixtures')
