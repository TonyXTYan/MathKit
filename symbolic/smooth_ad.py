"""Independent exact-stored symbolic gradients/Hessians; no runtime AD reused."""
import argparse,math,random,pathlib,sys
import sympy as sp
import mpmath as mp
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from python.smooth_ad import smooth_graph
mp.mp.dps=100
def rational(x):return sp.Rational(float(x))
def exprs(nodes,variables):
    es=[]
    for op,a,b in nodes:
        if op==0:y=rational(a)
        elif op==1:y=variables[a]
        else:
            u=es[a];v=es[b] if op in (2,3,4,6) else None
            y={2:lambda:u+v,3:lambda:u-v,4:lambda:u*v,5:lambda:-u,6:lambda:u/v,
               7:lambda:sp.sin(u),8:lambda:sp.cos(u),9:lambda:sp.exp(u),10:lambda:sp.log(u),11:lambda:sp.sqrt(u),12:lambda:u**b}[op]()
        es.append(y)
    return es
def reference(nodes,x,out,d,w):
    z=sp.symbols(f'x0:{len(x)}');es=exprs(nodes,z);sub=dict(zip(z,map(rational,x)))
    d=list(map(rational,d));w=list(map(rational,w));direction=lambda e:sum(sp.diff(e,t)*v for t,v in zip(z,d))
    f=sum(es[i]*v for i,v in zip(out,w));j=[direction(e) for e in es];s=[direction(e) for e in j]
    def val(e):return float(sp.N(e.subs(sub),90))
    return dict(values=list(map(val,es)),tangent=list(map(val,j)),second=list(map(val,s)),
        outputValues=[val(es[i]) for i in out],jvp=[val(j[i]) for i in out],directionalSecond=[val(s[i]) for i in out],
        vjp=[val(sp.diff(f,t)) for t in z],hvp=[val(direction(sp.diff(f,t))) for t in z],
        weightedValue=[val(f)],weightedDirectionalSecond=[val(direction(direction(f)))])
FIELDS=('values','tangent','second','outputValues','jvp','directionalSecond','vjp','hvp','weightedValue','weightedDirectionalSecond')
def flatten(r):return [v for k in FIELDS for v in (r[k] if isinstance(r[k],list) else [r[k]])]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args()
    rng=random.Random(147);rows=[];worst=0
    cases=[
      ([[1,0,0],[4,0,0],[7,1,0]],[.5],[1,2],[2],[3,4]),
      ([[1,0,0],[1,1,0],[6,0,1],[9,2,0],[10,3,0],[11,3,0],[8,5,0]],[.5,1.1],[2,4,6,2],[1.3,-.4],[2,-1,.7,-.3]),
      ([[1,0,0],[12,0,0],[12,0,1],[12,0,2]],[0.],[1,2,3],[2.],[1.,1.,1.]),
      ([[1,0,0],[12,0,-3],[12,0,7]],[1.25],[1,2],[.9],[.1,1.]),
      ([[1,0,0],[1,0,0],[3,0,1],[2,0,1],[6,0,1]],[2.],[2,3,4],[3.],[1.,2.,3.]),
      ([[1,0,0],[10,0,0],[11,0,0]],[1e-30],[1,2],[1e-30],[1e-10,1.]),
      ([[1,0,0],[9,0,0]],[-230.],[1],[1.],[1.]),
      ([[1,0,0],[9,0,0]],[230.],[1],[.25],[.5]),
      ([[1,0,0],[7,0,0],[8,0,0]],[1048576.],[1,2],[.25],[.5,1.]),
      ([[1,0,0],[6,0,0]],[1e40],[1],[1e40],[1.]),
      ([[1,0,0]],[1.],[0,0,0],[1.],[1e100,1.,-1e100]),
      ([[1,0,0],[0,1.0000000000000002,0],[3,0,1],[12,2,2]],[1.0000000000000004],[2,3],[1.],[1.,1.])
    ]
    # Random smooth compositions with controlled positive branches; actual
    # independently evaluates symbolic expressions at exact stored inputs.
    for trial in range(54):
        n=rng.randint(1,3);nodes=[[1,i,0] for i in range(n)]+[[0,1.,0]]
        for _ in range(7):
            op=rng.randint(2,12);a=rng.randrange(len(nodes))
            if op in (6,10,11):
                nodes.append([4,a,a]);nodes.append([2,len(nodes)-1,n]);a=len(nodes)-1
            b=rng.randrange(len(nodes)) if op in (2,3,4,6) else rng.randint(0,3) if op==12 else 0
            nodes.append([op,a,b])
        x=[rng.uniform(.2,1.3) for _ in range(n)];d=[rng.uniform(-1,1) for _ in range(n)]
        out=[len(nodes)-1,rng.randrange(len(nodes)),rng.randrange(len(nodes))];w=[rng.uniform(-1,1) for _ in out]
        try:smooth_graph(nodes,x,out,d,w)
        except ValueError:continue
        cases.append((nodes,x,out,d,w))
    for nodes,x,out,d,w in cases:
        want=reference(nodes,x,out,d,w);got=smooth_graph(nodes,x,out,d,w)
        av,bv=flatten(got),flatten(want)
        for a,b in zip(av,bv):
            err=abs(a-b)/max(1,abs(b));worst=max(worst,err)
            assert err<2e-10,(nodes,x,a,b,err)
        assert abs(sum(a*b for a,b in zip(got['vjp'],d))-sum(a*b for a,b in zip(got['jvp'],w)))<=2e-10*max(1,abs(sum(a*b for a,b in zip(got['jvp'],w))))
        row=[';'.join(','.join(map(str,r)) for r in nodes),','.join(map(str,x)),','.join(map(str,out)),','.join(map(str,d)),','.join(map(str,w)),','.join(map(str,bv))]
        rows.append('|'.join(row))
    # Finite directional check on a smooth nontrivial graph, no near-boundary claims.
    z=mp.mpf('0.7');h=mp.mpf('1e-25');f=lambda t:mp.sin(t*t)+mp.exp(t)
    g=smooth_graph([[1,0,0],[4,0,0],[7,1,0],[9,0,0],[2,2,3]],[float(z)],[4],[1.],[1.])
    assert abs(g['vjp'][0]-float((f(z+h)-f(z-h))/(2*h)))<1e-12
    assert abs(g['hvp'][0]-float((f(z+h)-2*f(z)+f(z-h))/h**2))<1e-12
    content='\n'.join(rows)+'\n';p=ROOT/'tests/fixtures-smooth-ad.txt'
    if args.write:p.write_text(content)
    else:assert p.read_text()==content
    print(f'{len(rows)} independent exact-stored SymPy graph fixtures, {sum(len(r.split("|")[-1].split(",")) for r in rows)} expected scalars, worst scaled error {worst:.3g}; adjoint and high precision finite differences')
if __name__=='__main__':main()
