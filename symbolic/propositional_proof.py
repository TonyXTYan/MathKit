"""Independent structural derivation oracle and 256-bit semantic valuation reference."""
from pathlib import Path
import random,sys
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.propositional_proof import check_propositional_proof,propositional_counterexample
F={"false":"F","and":"C","or":"D","imp":"I"}
P={"impI":"II","impE":"IE","andI":"AI","andL":"AL","andR":"AR","orL":"OL","orR":"OR","orE":"OE","falseE":"FE"}
def fc(f):
    if f is None:return '-'
    if f[0]=='atom':return 'A'+str(f[1])
    return F[f[0]]+(','+fc(f[1])+','+fc(f[2]) if len(f)==3 else '')
def pc(p):
    t=p[0]
    if t=='assume':return 'H'+str(p[1])
    if t in ('impI','orR','falseE'):return P[t]+','+fc(p[1])+','+pc(p[2])
    if t=='orL':return P[t]+','+pc(p[1])+','+fc(p[2])
    return P[t]+','+','.join(pc(q) for q in p[1:])
def hs(ctx):return ';'.join(fc(f) for f in ctx) or 'E'
def pathstr(p):return '.'.join(map(str,p)) or 'E'
class Bad(Exception):
    def __init__(self,kind,path,expected=None,actual=None):self.sig='bad:'+kind+':'+pathstr(path)+':'+fc(expected)+':'+fc(actual)
def derive(p,ctx,path,steps):
    t=p[0]
    def child(i):return derive(p[i],ctx,path+(i,),steps)
    def scoped(i,h):return derive(p[i],(h,*ctx),path+(i,),steps)
    if t=='assume':
        if p[1]>=len(ctx):raise Bad('assumptionOutOfScope',path)
        f=ctx[p[1]]
    elif t=='impI':f=['imp',p[1],scoped(2,p[1])]
    elif t=='impE':
        a,b=child(1),child(2)
        if a[0]!='imp':raise Bad('expectedImplication',path,None,a)
        if a[1]!=b:raise Bad('argumentMismatch',path,a[1],b)
        f=a[2]
    elif t=='andI':f=['and',child(1),child(2)]
    elif t=='andL' or t=='andR':
        a=child(1)
        if a[0]!='and':raise Bad('expectedConjunction',path,None,a)
        f=a[1 if t=='andL' else 2]
    elif t=='orL':f=['or',child(1),p[2]]
    elif t=='orR':f=['or',p[1],child(2)]
    elif t=='orE':
        d=child(1)
        if d[0]!='or':raise Bad('expectedDisjunction',path,None,d)
        a,b=scoped(2,d[1]),scoped(3,d[2])
        if a!=b:raise Bad('branchMismatch',path,a,b)
        f=a
    else:
        a=child(2)
        if a!=['false']:raise Bad('expectedFalse',path,['false'],a)
        f=p[1]
    steps.append((path,t,len(ctx),f))
    return f
ALL=(1<<256)-1
ATOM=[sum(1<<m for m in range(256) if m>>i&1) for i in range(8)]
def semantics(f):
    if f[0]=='false':return 0
    if f[0]=='atom':return ATOM[f[1]]
    a,b=semantics(f[1]),semantics(f[2])
    return a&b if f[0]=='and' else a|b if f[0]=='or' else (ALL^a)|b
SYMBOLS=sp.symbols('P0:8')
def symbolic_formula(f):
    if f[0]=='false':return sp.false
    if f[0]=='atom':return SYMBOLS[f[1]]
    a,b=symbolic_formula(f[1]),symbolic_formula(f[2])
    return sp.And(a,b) if f[0]=='and' else sp.Or(a,b) if f[0]=='or' else sp.Implies(a,b)
def symbolic_counter(ctx,goal):
    return sp.satisfiable(sp.And(*(symbolic_formula(f) for f in ctx),sp.Not(symbolic_formula(goal)))) is not False
def counter(ctx,goal):
    v=ALL
    for f in ctx:v&=semantics(f)
    v&=ALL^semantics(goal)
    return None if v==0 else (v&-v).bit_length()-1
def sig_runtime(r):
    if r['valid']:return 'ok'
    w=r['witness'];return 'bad:'+w['kind']+':'+pathstr(w['path'])+':'+fc(w['expected'])+':'+fc(w['actual'])
def stepstr(steps):return ';'.join(pathstr(path)+'/'+rule+'/'+str(depth)+'/'+fc(f) for path,rule,depth,f in steps) or 'E'
def proof_line(ctx,goal,p):
    steps=[]
    try:
        actual=derive(p,tuple(ctx),(),steps)
        if actual!=goal:raise Bad('goalMismatch',(),goal,actual)
        sig='ok';assert counter(ctx,goal) is None and not symbolic_counter(ctx,goal)
    except Bad as b:sig=b.sig;steps=[]
    r=check_propositional_proof(ctx,goal,p);assert sig_runtime(r)==sig
    assert stepstr(steps)==stepstr([(q['path'],q['rule'],q['contextDepth'],q['formula']) for q in r['steps']])
    return '|'.join(['P',hs(ctx),fc(goal),pc(p),sig,stepstr(steps),r['lean'] or '-']),r['lean']
def counter_line(ctx,goal):
    m=counter(ctx,goal)
    assert symbolic_counter(ctx,goal)==(m is not None)
    r=propositional_counterexample(ctx,goal);assert r['classicallyValid']==(m is None)
    assert r['counterexample']==(None if m is None else [bool(m>>i&1) for i in range(8)])
    assert r['testedAssignments']==(256 if m is None else m+1)
    return '|'.join(['B',hs(ctx),fc(goal),'-' if m is None else str(m),str(256 if m is None else m+1)])
def cases():
    a,b,c=['atom',0],['atom',1],['atom',2];z=['false'];h=lambda i:['assume',i]
    explicit=[
      ([a],a,h(0)),([],['imp',a,a],['impI',a,h(0)]),
      ([],['imp',a,['imp',b,a]],['impI',a,['impI',b,h(1)]]),
      ([['imp',a,b],a],b,['impE',h(0),h(1)]),
      ([a,b],['and',a,b],['andI',h(0),h(1)]),
      ([['and',a,b]],b,['andR',h(0)]),([['and',a,b]],a,['andL',h(0)]),
      ([a],['or',a,b],['orL',h(0),b]),([b],['or',a,b],['orR',a,h(0)]),
      ([['or',a,b],['imp',a,c],['imp',b,c]],c,['orE',h(0),['impE',h(2),h(0)],['impE',h(3),h(0)]]),
      ([z],c,['falseE',c,h(0)]),
      ([],['imp',['or',a,b],['or',b,a]],['impI',['or',a,b],['orE',h(0),['orR',b,h(0)],['orL',h(0),a]]]),
      ([],['imp',a,['imp',['imp',a,z],z]],['impI',a,['impI',['imp',a,z],['impE',h(0),h(1)]]]),
      ([],a,h(0)),([a],b,h(0)),([a,b],a,['impE',h(0),h(1)]),([['imp',a,b],c],b,['impE',h(0),h(1)]),
      ([a],a,['andL',h(0)]),([a],a,['andR',h(0)]),([a],a,['orE',h(0),h(0),h(0)]),
      ([['or',a,b]],a,['orE',h(0),h(0),h(0)]),([a],b,['falseE',b,h(0)]),
      ([],['imp',a,a],['impI',a,h(1)]),([],['or',a,['imp',a,z]],['orL',h(0),['imp',a,z]])
    ]
    for ctx,g,p in explicit:yield proof_line(ctx,g,p)
    rng=random.Random(187)
    def form(d):
        if d==0 or rng.random()<.5:return ['false'] if rng.random()<.15 else ['atom',rng.randrange(8)]
        return [rng.choice(['and','or','imp']),form(d-1),form(d-1)]
    def gen(ctx,depth):
        if depth==0 or (ctx and rng.random()<.3):
            if ctx:i=rng.randrange(len(ctx));return h(i),ctx[i]
            a=form(1);return ['impI',a,h(0)],['imp',a,a]
        r=rng.randrange(7)
        if r==0:
            a=form(1);p,b=gen([a,*ctx],depth-1);return ['impI',a,p],['imp',a,b]
        if r==1:
            p,a=gen(ctx,depth-1);q,b=gen(ctx,depth-1);return ['andI',p,q],['and',a,b]
        if r==2:
            p,a=gen(ctx,depth-1);b=form(1);return ['orL',p,b],['or',a,b]
        if r==3:
            p,b=gen(ctx,depth-1);a=form(1);return ['orR',a,p],['or',a,b]
        if r==4:
            q,a=gen(ctx,depth-1);p,b=gen([a,*ctx],depth-1);return ['impE',['impI',a,p],q],b
        if r==5 and ctx:
            a,b=form(0),form(0);q,x=gen(ctx,depth-1);i=rng.randrange(len(ctx))
            return ['orE',['orL',q,b],h(i+1),h(i+1)],ctx[i]
        q,a=gen(ctx,depth-1);p,b=gen(ctx,depth-1);return ['andL',['andI',q,p]],a
    for _ in range(100):
        ctx=[form(2) for _ in range(rng.randrange(5))];p,g=gen(ctx,3);yield proof_line(ctx,g,p)
        wrong=form(2);yield proof_line(ctx,wrong,p)
    for _ in range(60):
        ctx=[form(2) for _ in range(rng.randrange(4))];g=form(2)
        p=rng.choice([['assume',rng.randrange(8)],['impE',h(0),h(1)],['andR',h(0)],['orE',h(0),h(0),h(0)],['falseE',g,h(0)]])
        yield proof_line(ctx,g,p)
    for ctx,g in [([],['or',a,['imp',a,z]]),([a],b),([z],a),([],z),([a,['imp',a,b]],b)]+[([form(3) for _ in range(rng.randrange(5))],form(4)) for _ in range(100)]:
        yield counter_line(ctx,g),None
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1];fixture=root/'tests/fixtures/propositional-proof.txt';generated=root/'lean/GeneratedPropositional.lean'
    results=list(cases());data='\n'.join(r[0] for r in results)+'\n'
    terms=[r[1] for r in results if r[1] is not None]
    source='set_option linter.unusedVariables false\n'+''.join(f'namespace GeneratedProof{i}\n{t}\nend GeneratedProof{i}\n' for i,t in enumerate(terms))
    if '--write' in sys.argv:fixture.write_text(data);generated.write_text(source)
    else:assert fixture.read_text()==data and generated.read_text()==source
    print(f'{len(results)} independent derivation / 256-bit valuation fixtures; {len(terms)} generated Lean theorems')
