"""Independent SymPy symbolic DAG oracle, exact rational enclosure probes.
Run from repo root. --write regenerates deterministic fixtures."""
import random
import sys
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.exact_graph import (exact_graph_forward,exact_graph_reverse,exact_graph_intervals,
                                exact_graph_root_bracket,exact_graph_integral_bounds)
R=random.Random(74075)
PATH=Path("tests/fixtures/exact-graph.tsv")

def expressions(g,x,repl=None):
    e=[]
    for i,(op,a,b) in enumerate(g):
        if repl is not None and i==repl[0]:v=repl[1]
        elif op==0:v=s.Integer(a)
        elif op==1:v=x[a]
        elif op==2:v=e[a]+e[b]
        elif op==3:v=e[a]-e[b]
        elif op==4:v=e[a]*e[b]
        else:v=-e[a]
        e.append(v)
    return e

def encode(xs):return ",".join(map(str,xs))
def flatten(x):return [v for row in x for v in row]

def cases():
    # Reused subexpressions, repeated operand, repeated variable, dead nodes, constant output.
    yield [[1,0,0],[1,1,0],[4,0,1],[2,2,2],[3,3,0],[5,4,0]], [2,-3], [[-2,3],[-4,2]]
    yield [[1,0,0],[1,0,0],[3,0,1],[4,2,2],[0,7,0]], [3], [[-2,4]]
    yield [[1,0,0],[4,0,0],[0,2,0],[3,1,2]], [3], [[-2,3]]
    yield [[0,9007199254740991,0]], [0], [[0,1]]
    for _ in range(96):
        n=R.randint(1,4)
        g=[[1,i,0] for i in range(n)]+[[0,R.randint(-3,3),0]]
        for j in range(R.randint(3,12)):
            op=R.randint(0,5)
            if op==0:g.append([op,R.randint(-3,3),0])
            elif op==1:g.append([op,R.randrange(n),0])
            else:g.append([op,R.randrange(len(g)),0 if op==5 else R.randrange(len(g))])
        x=[R.randint(-2,2) for _ in range(n)]
        box=[[R.randint(-3,0),R.randint(0,3)] for _ in range(n)]
        yield g,x,box

rows=[]; probes=0
for g,x,box in cases():
    sym=s.symbols("x:"+str(len(x)));e=expressions(g,sym);sub=dict(zip(sym,x))
    vals=[int(v.subs(sub)) for v in e]
    grads=[[int(s.diff(v,t).subs(sub)) for t in sym] for v in e]
    z=s.Symbol("replaced")
    adj=[int(s.diff(expressions(g,sym,(i,z))[-1],z).subs({**sub,z:vals[i]})) for i in range(len(g))]
    # Independent interval oracle: immediate operation on independent formal variables,
    # explicit corner enumeration; multilinearity means extrema at vertices.
    I=[]
    a0,b0=s.symbols('a b')
    for op,a,b in g:
        if op==0:I.append([a,a])
        elif op==1:I.append(box[a][:])
        else:
            f={2:a0+b0,3:a0-b0,4:a0*b0,5:-a0}[op]
            corners=[int(f.subs({a0:u,b0:v})) for u in I[a] for v in (I[b] if op!=5 else [0])]
            I.append([min(corners),max(corners)])
    assert exact_graph_forward(g,x)==dict(values=vals,gradients=grads,value=vals[-1],gradient=grads[-1])
    assert exact_graph_reverse(g,x)==dict(values=vals,adjoints=adj,value=vals[-1],gradient=grads[-1])
    assert exact_graph_intervals(g,box)==dict(intervals=I,interval=I[-1])
    for k in range(6):
        xx=[s.Rational(l*5+(u-l)*R.randint(0,5),5) for l,u in box]
        for val,(l,u) in zip(e,I):
            p=val.subs(dict(zip(sym,xx)));assert l<=p<=u
            probes+=1
    rows.append("\t".join([";".join(encode(r) for r in g),encode(x),encode(flatten(box)),encode(vals),encode(flatten(grads)),encode(adj),encode(flatten(I))]))
data="\n".join(rows)+"\n"
if "--write" in sys.argv:PATH.write_text(data)
else:assert PATH.read_text()==data
# Exact independent polynomial integrals and endpoint/bracket conditions.
for power in range(1,7):
    g=[[1,0,0]]
    for k in range(1,power):g.append([4,len(g)-1,0])
    for c in [-5,0,7]:
        g2=g+[[0,c,0],[2,len(g)-1,len(g)]]
        expr=expressions(g2,[s.Symbol('t')])[-1]
        for p in [[-3,-1,0,2],[-1,0,1,2],[0,1,3]]:
            l,u=exact_graph_integral_bounds(g2,p)
            value=s.integrate(expr,(s.Symbol('t'),p[0],p[-1]))
            assert l<=value<=u
            w=exact_graph_root_bracket(g2,p[0],p[-1])
            a,b=[expr.subs(s.Symbol('t'),v) for v in (p[0],p[-1])]
            assert w['endpointValues']==[a,b] and w['bracket']==bool(a*b<=0)
print(f"{len(rows)} independent symbolic graph/gradient/adjoint/interval cases; {probes} rational node enclosure probes; 54 exact integral/bracket cases")
