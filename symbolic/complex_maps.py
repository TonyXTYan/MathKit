"""Independent SymPy exact/50-digit map and Laurent contour references."""
from pathlib import Path
import sympy as s
from sympy.geometry import Point,Segment,Ray
Q=s.Rational
ROOT=Path(__file__).resolve().parents[1]
def z(p):return p[0]+s.I*p[1]
def xy(w):return list(s.expand_complex(w).as_real_imag())
def flat(v):return [x for p in v for x in p]
def fmt(x):return format(float(s.N(x,50)),'.17g')
def line(k,a,b):return k+'|'+','.join(map(fmt,a))+'|'+(','.join(map(fmt,b)) if b is not None else 'error')
def edges(v):return zip(v,v[1:]+v[:1])
def winding(v,p):
    point=Point(p)
    for a,b in edges(v):
        if (point==Point(a) if a==b else Segment(Point(a),Point(b)).contains(point)):raise ValueError("Pole on contour")
    # Independent high-precision principal argument of each ratio, rather
    # than the implementation's exact oriented-ray crossing.
    angle=sum(s.arg((z(b)-z(p))/(z(a)-z(p))) for a,b in edges(v))
    return int(round(float(s.N(angle/(2*s.pi),50))))
def cut(v):
    ray=Ray(Point(0,0),Point(-1,0))
    return int(any(bool(Segment(Point(a),Point(b)).intersection(ray)) for a,b in edges(v)))
def midpoint(v,terms,n):
    result=s.S.Zero
    for a,b in edges(v):
        a,b=z(a),z(b);d=b-a
        for j in range(n):
            w=a+d*Q(2*j+1,2*n)
            result+=sum(s.expand_complex(z(r)/(w-z(p))**m) for p,r,m in terms)*d/n
    return s.expand_complex(result)
def contour(v,terms,n):
    wn=[winding(v,p) for p,_,_ in terms]
    pred=2*s.pi*s.I*sum(z(r)*w for (_,r,m),w in zip(terms,wn) if m==1)
    fine=midpoint(v,terms,2*n);coarse=midpoint(v,terms,n)
    distances=[min(Segment(Point(a),Point(b)).distance(Point(p)) for a,b in edges(v)) for p,_,_ in terms]
    dist=min(distances)
    # For same-pole/same-order terms use the exact aggregate coefficient.
    groups={}
    for (p,r,m),d in zip(terms,distances):
        key=(p,m)
        groups[key]=(groups.get(key,(s.S.Zero,d))[0]+z(r),d)
    derivative_bound=sum(s.Abs(r)*m*(m+1)/d**(m+2) for (_,m),(r,d) in groups.items())
    length_cube=sum(Point(a).distance(Point(b))**3 for a,b in edges(v))
    truncation_bound=length_cube*derivative_bound/(24*(2*n)**2)
    delta=xy(fine-coarse);err=s.sqrt(sum(x*x for x in delta))/3
    args=[n,len(v),*flat(v),len(terms),*[q for p,r,m in terms for q in [*p,*r,m]]]
    return line("contour",args,[*xy(fine),*xy(pred),dist,truncation_bound,err,len(v)*3*n,*wn])
def corpus():
    out=[]
    for a,b in [((1,2),(3,-4)),((-2,3),(-1,-2)),((0,0),(1,0)),((Q(1,3),Q(2,5)),(Q(3,7),Q(1,2)))]:
        for name,expr in [("add",z(a)+z(b)),("mul",z(a)*z(b)),("div",z(a)/z(b))]:
            out.append(line(name,[*a,*b],xy(expr)))
    for p in [(1,0),(-4,0),(0,3),(0,-3),(-3,4),(-3,-4),(Q(1,3),Q(-1,5))]:
        for name,fun in [("exp",s.exp),("sqrt",s.sqrt),("log",s.log)]:
            out.append(line(name,p,xy(fun(z(p)))))
    out.append(line("sqrt",[0,0],[0,0]));out.append(line("log",[0,0],None));out.append(line("div",[1,2,0,0],None))
    w=s.symbols("w")
    for p,a in [((2,-1),[(1,0),(2,1),(3,-2)]),((0,0),[(1,-2)]),((-1,2),[(0,1),(1,0),(-2,1),(0,2)])]:
        f=sum(z(c)*w**i for i,c in enumerate(a));out.append(line("poly",[*p,len(a),*flat(a)],xy(f.subs(w,z(p)))+xy(s.diff(f,w).subs(w,z(p)))))
    for p,a,b in [((1,2),[(1,0),(0,1),(1,0)],[(2,0),(1,0)]),((0,0),[(1,0)],[(0,0),(1,0)])]:
        f=sum(z(c)*w**i for i,c in enumerate(a));g=sum(z(c)*w**i for i,c in enumerate(b))
        expected=None if g.subs(w,z(p))==0 else xy((f/g).subs(w,z(p)))+xy(s.diff(f/g,w).subs(w,z(p)))
        out.append(line("rational",[*p,len(a),*flat(a),len(b),*flat(b)],expected))
    for a,b,c,d,p in [((1,0),(0,0),(0,0),(1,0),(2,3)),((0,0),(1,0),(1,0),(0,0),(2,-1)),
                      ((1,1),(2,0),(1,-1),(3,1),(-2,1)),((1,0),(2,0),(2,0),(4,0),(1,1)),
                      ((1,0),(0,0),(1,0),(-1,0),(1,0))]:
        den=z(c)*w+z(d);det=z(a)*z(d)-z(b)*z(c);f=(z(a)*w+z(b))/den
        expected=None if det==0 or den.subs(w,z(p))==0 else xy(f.subs(w,z(p)))+xy(s.diff(f,w).subs(w,z(p)))
        out.append(line("mobius",flat([a,b,c,d,p]),expected))
    sq=[(-2,-2),(2,-2),(2,2),(-2,2)]
    for v,p in [(sq,(0,0)),(sq[::-1],(0,0)),(sq+sq,(0,0)),(sq,(4,0)),(sq,(2,0)),(sq,(-2,-2)),
                (sq+[sq[0]],(0,0)),([(0,0),(1000000,999999),(1000000,0)],(1,1)),
                ([(-4,-4),(4,4),(-4,4),(4,-4)],(0,3)),([(-4,-4),(4,4),(-4,4),(4,-4)],(0,0)),
                ([(3,-1),(5,0),(3,1)],(0,0))]:
        try:expected=[winding(v,p)]
        except ValueError:expected=None
        out.append(line("winding",[*p,*flat(v)],expected))
    for v in [sq,[(1,-2),(4,-2),(4,2),(1,2)],[(-1,-2),(-1,2),(2,2)],[(0,0),(2,2)],[(1,0),(2,0)],
              [(-3,0),(-1,0)],[(-2,1),(2,2),(2,3)]]:
        out.append(line("cut",flat(v),[cut(v)]))
    for v,terms,n in [(sq,[((0,0),(1,0),1)],8),(sq[::-1],[((0,0),(1,0),1)],8),
                      (sq+sq,[((0,0),(1,0),1)],4),(sq,[((4,0),(1,0),1)],8),
                      (sq,[((0,0),(2,-1),1),((0,0),(1,2),2),((4,0),(1,0),3)],8),
                      (sq,[((1,0),(1,0),4)],8),([(0,0),(4,0),(0,4)],[((1,1),(2,1),1)],8), ([(0,0),(1000000,999999),(1000000,0)],[((1,1),(1,0),1)],4)]:
        out.append(contour(v,terms,n))
    # Exact cancellation: use the stored dyadic integer of the binary64 1e100
    # (both signs cancel, so the surviving residue is exactly 1).
    for big in [10**16,Q(float(1e100))]:
        for rs in [(big,1,-big),(big,-big,1),(-big,1,big)]:
            for v in (sq,sq[::-1]):
                out.append(contour(v,[((0,0),(r,0),1) for r in rs],8))
    out.append(contour(sq,[((0,0),(10**16,0),1),((0,0),(0,1),1),((0,0),(-10**16,0),1)],8))
    out.append(contour(sq,[((0,0),(10**16,0),2),((0,0),(1,0),2),((0,0),(-10**16,0),2)],8))
    out.append(contour(sq,[((0,0),(1,0),1),((0,0),(-1,0),1)],8))
    return '\n'.join(out)+'\n'
def main():
    output=corpus();assert (ROOT/"tests/analysis/complex-fixtures.txt").read_text()==output
    print(f"SymPy: {len(output.splitlines())} independent complex and contour cases")
if __name__=="__main__":main()
