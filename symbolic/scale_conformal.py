"""Independent exact SymPy normalized transfer powers and affine Möbius limits."""
from pathlib import Path
import random,sys
import sympy as s
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import scale_conformal as runtime
t,z=s.symbols('t z')
def decimation(n,d,steps):
    T=s.Matrix([[d+n,d-n],[d-n,d+n]])/(2*d);rows=[]
    for i in range(steps+1):
        b=2**i;U=T**b;u=n**b;v=d**b
        assert U==s.Matrix([[v+u,v-u],[v-u,v+u]])/(2*v)
        derivative=s.diff(t**b,t)
        assert derivative.subs(t,s.Rational(n,d))==s.Rational(b*n**(b-1),d**(b-1))
        rows.append([b,u,v,v+u,v-u,2*v,2*u,v,b*n**(b-1),d**(b-1)])
    return dict(rows=rows,fixedPoints=[[0,1,0,1],[1,1,2,1]])
def matrix(m):return s.Matrix(2,2,m)
def wedge(p,q):return int(s.Matrix.hstack(s.Matrix(p),s.Matrix(q)).det())
def affine_ratio(p):
    values=[s.Rational(x,y) if y else z for x,y in p];a,b,c,d=values
    r=s.cancel((a-c)*(b-d)/((a-d)*(b-c)))
    return s.limit(r,z,s.oo) if z in values else r
def cross(m,p):
    M=matrix(m);det=int(M.det())
    if not det:raise ValueError("singular")
    w=[wedge(a,b) for a,b in combinations(p,2)]
    if not all(w):raise ValueError("duplicate point")
    transformed=[list(map(int,M*s.Matrix(q))) for q in p];zz=[wedge(a,b) for a,b in combinations(transformed,2)]
    ratio=[w[1]*w[4],w[2]*w[3]];tr=[zz[1]*zz[4],zz[2]*zz[3]]
    assert affine_ratio(p)==affine_ratio(transformed)==s.Rational(*ratio)==s.Rational(*tr)
    return dict(determinant=det,transformed=transformed,wedgeProducts=w,transformedWedges=zz,ratio=ratio,transformedRatio=tr)
def twopoint(m,p,q):
    M=matrix(m);det=int(M.det());w=wedge(p,q)
    u,v=[list(map(int,M*s.Matrix(a))) for a in [p,q]];zz=wedge(u,v)
    if not all([det,w,p[1],q[1],u[1],v[1]]):raise ValueError("invalid finite chart")
    x,y=s.Rational(*p),s.Rational(*q);f=(m[0]*z+m[1])/(m[2]*z+m[3]);df=s.diff(f,z)
    fx,fy=f.subs(z,x),f.subs(z,y);true=1/(x-y)**2
    assert (df.subs(z,x)*df.subs(z,y)/(fx-fy)**2)==true
    corr=[(p[1]*q[1])**2,w*w];tc=[(u[1]*v[1])**2,zz*zz];dx=[det*p[1]**2,u[1]**2];dy=[det*q[1]**2,v[1]**2]
    weighted=[tc[0]*dx[0]*dy[0],tc[1]*dx[1]*dy[1]]
    assert s.Rational(*corr)==true==s.Rational(*weighted) and s.Rational(*dx)==df.subs(z,x) and s.Rational(*dy)==df.subs(z,y)
    return dict(determinant=det,transformed=[u,v],correlator=corr,transformedCorrelator=tc,derivatives=[dx,dy],weighted=weighted)
def csv(a):return ','.join(map(str,a))
def flat(a):return csv([v for row in a for v in row])
def generate():
    rng=random.Random(133);lines=[];rg=cr=tp=reject=0
    for d in range(1,9):
        for n in range(-d,d+1):
            for steps in range(4):
                r=decimation(n,d,steps);assert runtime.ising_decimation_certificate(n,d,steps)==r;rg+=1
                if steps==3 or (n in [-d,0,d] and steps==0):lines.append('|'.join(['R',csv([n,d,steps]),flat(r['rows']),flat(r['fixedPoints'])]))
    cases=[([0,1,1,0],[[1,0],[0,1],[1,1],[-1,1]]),([4,-4,-4,-4],[[4,4],[-4,4],[4,0],[0,-4]]),([1,2,0,1],[[1,0],[0,1],[1,1],[2,1]]),([-1,0,0,1],[[1,0],[0,1],[1,1],[2,1]])]
    for _ in range(140):
        m=[rng.randint(-4,4) for _ in range(4)]
        p=[]
        for j in range(4):
            q=[0,0]
            while q==[0,0]:q=[rng.randint(-4,4),rng.randint(-4,4)]
            p.append(q)
        cases.append((m,p))
    for m,p in cases:
        try:r=cross(m,p)
        except ValueError:
            try:runtime.projective_cross_ratio_certificate(m,p)
            except ValueError:reject+=1
            else:raise AssertionError("cross invalid accepted")
            continue
        assert runtime.projective_cross_ratio_certificate(m,p)==r;cr+=1
        if cr<=80:lines.append('|'.join(['C',csv(m),flat(p),flat(r['transformed']),csv([r['determinant'],*r['wedgeProducts'],*r['transformedWedges'],*r['ratio'],*r['transformedRatio']])]))
    for m,p in cases:
        try:r=twopoint(m,p[0],p[1])
        except ValueError:
            try:runtime.two_point_weight_certificate(m,p[0],p[1])
            except ValueError:reject+=1
            else:raise AssertionError("two point invalid accepted")
            continue
        assert runtime.two_point_weight_certificate(m,p[0],p[1])==r;tp+=1
        if tp<=80:lines.append('|'.join(['T',csv(m),flat(p[:2]),flat(r['transformed']),csv([r['determinant'],*r['correlator'],*r['transformedCorrelator'],*r['derivatives'][0],*r['derivatives'][1],*r['weighted']])]))
    print('independent exact RG/cross/two-point/reject cases:',rg,cr,tp,reject,'shared',len(lines))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':
    Path('tests/fixtures/scale-conformal.txt').write_text(generate())
