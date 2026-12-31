"""Bounded fixed constructive natural deduction syntax; no user code interpretation."""
def array(x,lo,hi):
    if type(x) not in (list,tuple) or not lo<=len(x)<=hi:raise ValueError("AST array shape")
    return list(x)
def count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def formula(raw,s,depth=0):
    s["formulas"]+=1
    if depth>32 or s["formulas"]>512:raise ValueError("formula budget")
    a=array(raw,1,3);tag=a[0]
    if tag=="false" and len(a)==1:return [tag]
    if tag=="atom" and len(a)==2:return [tag,count(a[1],0,7)]
    if tag in ("and","or","imp") and len(a)==3:return [tag,formula(a[1],s,depth+1),formula(a[2],s,depth+1)]
    raise ValueError("formula syntax")
def proof(raw,s,depth=0):
    s["proofs"]+=1
    if depth>32 or s["proofs"]>128:raise ValueError("proof budget")
    a=array(raw,2,4);tag=a[0]
    def p(i):return proof(a[i],s,depth+1)
    def f(i):return formula(a[i],s)
    if tag=="assume" and len(a)==2:return [tag,count(a[1],0,47)]
    if tag in ("impI","orR","falseE") and len(a)==3:return [tag,f(1),p(2)]
    if tag in ("impE","andI") and len(a)==3:return [tag,p(1),p(2)]
    if tag in ("andL","andR") and len(a)==2:return [tag,p(1)]
    if tag=="orL" and len(a)==3:return [tag,p(1),f(2)]
    if tag=="orE" and len(a)==4:return [tag,p(1),p(2),p(3)]
    raise ValueError("proof syntax")
def formula_size(f,depth=0):
    if depth>32:raise ValueError("derived formula depth")
    n=1+formula_size(f[1],depth+1)+formula_size(f[2],depth+1) if len(f)==3 else 1
    if n>256:raise ValueError("derived formula budget")
    return n
def render(f):
    if f[0]=="false":return "False"
    if f[0]=="atom":return "P"+str(f[1])
    return "("+render(f[1])+" "+{"and":"∧","or":"∨","imp":"→"}[f[0]]+" "+render(f[2])+")"
def english(f):
    if f[0]=="false":return "False"
    if f[0]=="atom":return "P"+str(f[1])
    if f[0]=="imp":return "(if "+english(f[1])+" then "+english(f[2])+")"
    return "("+english(f[1])+" "+f[0]+" "+english(f[2])+")"
class RuleFailure(Exception):
    def __init__(self,kind,path,expected=None,actual=None):
        super().__init__(kind);self.witness=dict(kind=kind,path=path,expected=expected,actual=actual)
def reject(kind,path,expected=None,actual=None):raise RuleFailure(kind,path,expected,actual)
def typed(t,f):return "("+t+" : "+render(f)+")"
def infer(p,ctx,names,path,steps):
    tag=p[0]
    def child(i):return infer(p[i],ctx,names,path+[i],steps)
    def branch(i,h):return infer(p[i],[h]+ctx,["h"+str(len(ctx))]+names,path+[i],steps)
    def binder(h):return "(h"+str(len(ctx))+" : "+render(h)+")"
    if tag=="assume":
        if p[1]>=len(ctx):reject("assumptionOutOfScope",path)
        f,t=ctx[p[1]],names[p[1]]
    elif tag=="impI":
        h=p[1];b,bt=branch(2,h);f=["imp",h,b];t="(fun "+binder(h)+" => "+bt+")"
    elif tag=="impE":
        a,at=child(1);b,bt=child(2)
        if a[0]!="imp":reject("expectedImplication",path,None,a)
        if a[1]!=b:reject("argumentMismatch",path,a[1],b)
        f=a[2];t="("+at+" "+bt+")"
    elif tag=="andI":
        l,lt=child(1);r,rt=child(2);f=["and",l,r];t="(And.intro "+lt+" "+rt+")"
    elif tag in ("andL","andR"):
        a,at=child(1)
        if a[0]!="and":reject("expectedConjunction",path,None,a)
        f=a[1 if tag=="andL" else 2];t="(And."+("left" if tag=="andL" else "right")+" "+at+")"
    elif tag in ("orL","orR"):
        a,at=child(1 if tag=="orL" else 2);f=["or",a,p[2]] if tag=="orL" else ["or",p[1],a]
        t="(Or."+("inl" if tag=="orL" else "inr")+" "+at+")"
    elif tag=="orE":
        d,dt=child(1)
        if d[0]!="or":reject("expectedDisjunction",path,None,d)
        l,lt=branch(2,d[1]);r,rt=branch(3,d[2])
        if l!=r:reject("branchMismatch",path,l,r)
        f=l;t="(Or.elim "+dt+" (fun "+binder(d[1])+" => "+lt+") (fun "+binder(d[2])+" => "+rt+"))"
    else:
        a,at=child(2)
        if a[0]!="false":reject("expectedFalse",path,["false"],a)
        f=p[1];t="(False.elim "+at+")"
    formula_size(f);t=typed(t,f)
    if len(t)>65536:raise ValueError("generated term budget")
    steps.append(dict(path=path,rule=tag,contextDepth=len(ctx),formula=f,notation=render(f)))
    return f,t
def inputs(hyps,goal,s):
    ctx=[formula(h,s) for h in array(hyps,0,16)];target=formula(goal,s)
    for f in ctx+[target]:formula_size(f)
    return ctx,target
def check_propositional_proof(hypotheses,goal,derivation):
    s=dict(formulas=0,proofs=0);ctx,target=inputs(hypotheses,goal,s);p=proof(derivation,s);steps=[];names=["h"+str(i) for i in range(len(ctx))]
    try:
        f,t=infer(p,ctx,names,[],steps)
        if f!=target:reject("goalMismatch",[],target,f)
        vars="(P0 P1 P2 P3 P4 P5 P6 P7 : Prop)"
        hyps=" ".join("("+n+" : "+render(f)+")" for n,f in zip(names,ctx))
        lean="theorem checkedProof "+vars+(" "+hyps if hyps else "")+" : "+render(target)+" := "+t
        if len(lean)>65536:raise ValueError("generated theorem budget")
        return dict(valid=True,witness=None,steps=steps,lean=lean,notation=render(target),english=english(target))
    except RuleFailure as e:return dict(valid=False,witness=e.witness,steps=[],lean=None,notation=render(target),english=english(target))
def evaluate(f,bits):
    if f[0]=="false":return False
    if f[0]=="atom":return bits[f[1]]
    if f[0]=="and":return evaluate(f[1],bits) and evaluate(f[2],bits)
    if f[0]=="or":return evaluate(f[1],bits) or evaluate(f[2],bits)
    return not evaluate(f[1],bits) or evaluate(f[2],bits)
def propositional_counterexample(hypotheses,goal):
    ctx,target=inputs(hypotheses,goal,dict(formulas=0,proofs=0))
    for mask in range(256):
        bits=[bool(mask&(1<<i)) for i in range(8)]
        if all(evaluate(f,bits) for f in ctx) and not evaluate(target,bits):return dict(classicallyValid=False,counterexample=bits,testedAssignments=mask+1)
    return dict(classicallyValid=True,counterexample=None,testedAssignments=256)
