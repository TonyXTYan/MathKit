module PropositionalProofBackend
export check_propositional_proof,propositional_counterexample
function arr(x,lo,hi)
    (x isa AbstractVector||x isa Tuple)&&lo<=length(x)<=hi||throw(ArgumentError("AST array shape"));collect(x)
end
function countint(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"));Int(x)
end
mutable struct Budget
    formulas::Int
    proofs::Int
end
function formula(raw,s,depth=0)
    s.formulas+=1;depth<=32&&s.formulas<=512||throw(ArgumentError("formula budget"))
    a=arr(raw,1,3);tag=a[1];tag isa AbstractString||throw(ArgumentError("formula syntax"))
    tag=="false"&&length(a)==1&&return Any[tag]
    tag=="atom"&&length(a)==2&&return Any[tag,countint(a[2],0,7)]
    tag in ("and","or","imp")&&length(a)==3&&return Any[tag,formula(a[2],s,depth+1),formula(a[3],s,depth+1)]
    throw(ArgumentError("formula syntax"))
end
function proof(raw,s,depth=0)
    s.proofs+=1;depth<=32&&s.proofs<=128||throw(ArgumentError("proof budget"));a=arr(raw,2,4);tag=a[1];tag isa AbstractString||throw(ArgumentError("proof syntax"))
    p(i)=proof(a[i+1],s,depth+1);f(i)=formula(a[i+1],s)
    tag=="assume"&&length(a)==2&&return Any[tag,countint(a[2],0,47)]
    tag in ("impI","orR","falseE")&&length(a)==3&&return Any[tag,f(1),p(2)]
    tag in ("impE","andI")&&length(a)==3&&return Any[tag,p(1),p(2)]
    tag in ("andL","andR")&&length(a)==2&&return Any[tag,p(1)]
    tag=="orL"&&length(a)==3&&return Any[tag,p(1),f(2)]
    tag=="orE"&&length(a)==4&&return Any[tag,p(1),p(2),p(3)]
    throw(ArgumentError("proof syntax"))
end
function formula_size(f,depth=0)
    depth<=32||throw(ArgumentError("derived formula depth"));n=length(f)==3 ? 1+formula_size(f[2],depth+1)+formula_size(f[3],depth+1) : 1
    n<=256||throw(ArgumentError("derived formula budget"));n
end
function render(f)
    f[1]=="false"&&return "False";f[1]=="atom"&&return "P"*string(f[2])
    "("*render(f[2])*" "*(f[1]=="and" ? "∧" : f[1]=="or" ? "∨" : "→")*" "*render(f[3])*")"
end
function english(f)
    f[1]=="false"&&return "False";f[1]=="atom"&&return "P"*string(f[2])
    f[1]=="imp"&&return "(if "*english(f[2])*" then "*english(f[3])*")"
    "("*english(f[2])*" "*f[1]*" "*english(f[3])*")"
end
struct RuleFailure <: Exception
    witness::NamedTuple
end
reject(kind,path,expected=nothing,actual=nothing)=throw(RuleFailure((kind=kind,path=path,expected=expected,actual=actual)))
typed(t,f)="("*t*" : "*render(f)*")"
function infer(p,ctx,names,path,steps)
    tag=p[1]
    child(i)=infer(p[i+1],ctx,names,[path;i],steps)
    branch(i,h)=infer(p[i+1],Any[h,ctx...],["h"*string(length(ctx));names],[path;i],steps)
    binder(h)="(h"*string(length(ctx))*" : "*render(h)*")"
    if tag=="assume"
        p[2]<length(ctx)||reject("assumptionOutOfScope",path);f=ctx[p[2]+1];t=names[p[2]+1]
    elseif tag=="impI"
        h=p[2];b,bt=branch(2,h);f=Any["imp",h,b];t="(fun "*binder(h)*" => "*bt*")"
    elseif tag=="impE"
        a,at=child(1);b,bt=child(2);a[1]=="imp"||reject("expectedImplication",path,nothing,a);a[2]==b||reject("argumentMismatch",path,a[2],b)
        f=a[3];t="("*at*" "*bt*")"
    elseif tag=="andI"
        l,lt=child(1);r,rt=child(2);f=Any["and",l,r];t="(And.intro "*lt*" "*rt*")"
    elseif tag=="andL"||tag=="andR"
        a,at=child(1);a[1]=="and"||reject("expectedConjunction",path,nothing,a)
        f=a[tag=="andL" ? 2 : 3];t="(And."*(tag=="andL" ? "left" : "right")*" "*at*")"
    elseif tag=="orL"||tag=="orR"
        a,at=child(tag=="orL" ? 1 : 2);f=tag=="orL" ? Any["or",a,p[3]] : Any["or",p[2],a]
        t="(Or."*(tag=="orL" ? "inl" : "inr")*" "*at*")"
    elseif tag=="orE"
        d,dt=child(1);d[1]=="or"||reject("expectedDisjunction",path,nothing,d)
        l,lt=branch(2,d[2]);r,rt=branch(3,d[3]);l==r||reject("branchMismatch",path,l,r)
        f=l;t="(Or.elim "*dt*" (fun "*binder(d[2])*" => "*lt*") (fun "*binder(d[3])*" => "*rt*"))"
    else
        a,at=child(2);a[1]=="false"||reject("expectedFalse",path,Any["false"],a);f=p[2];t="(False.elim "*at*")"
    end
    formula_size(f);t=typed(t,f);length(t)<=65536||throw(ArgumentError("generated term budget"))
    push!(steps,(path=path,rule=tag,contextDepth=length(ctx),formula=f,notation=render(f)))
    f,t
end
function inputs(hypotheses,goal,s)
    ctx=[formula(h,s) for h in arr(hypotheses,0,16)];target=formula(goal,s);foreach(formula_size,ctx);formula_size(target)
    ctx,target
end
function check_propositional_proof(hypotheses,goal,derivation)
    s=Budget(0,0);ctx,target=inputs(hypotheses,goal,s);p=proof(derivation,s);steps=NamedTuple[];names=["h"*string(i) for i in 0:length(ctx)-1]
    try
        f,t=infer(p,ctx,names,Int[],steps);f==target||reject("goalMismatch",Int[],target,f)
        vars="(P0 P1 P2 P3 P4 P5 P6 P7 : Prop)";hyps=join(["("*n*" : "*render(f)*")" for (n,f) in zip(names,ctx)]," ")
        lean="theorem checkedProof "*vars*(isempty(hyps) ? "" : " "*hyps)*" : "*render(target)*" := "*t
        length(lean)<=65536||throw(ArgumentError("generated theorem budget"))
        (valid=true,witness=nothing,steps=steps,lean=lean,notation=render(target),english=english(target))
    catch e
        e isa RuleFailure||rethrow()
        (valid=false,witness=e.witness,steps=NamedTuple[],lean=nothing,notation=render(target),english=english(target))
    end
end
function evaluate(f,bits)
    f[1]=="false"&&return false;f[1]=="atom"&&return bits[f[2]+1]
    f[1]=="and"&&return evaluate(f[2],bits)&&evaluate(f[3],bits)
    f[1]=="or"&&return evaluate(f[2],bits)||evaluate(f[3],bits)
    !evaluate(f[2],bits)||evaluate(f[3],bits)
end
function propositional_counterexample(hypotheses,goal)
    ctx,target=inputs(hypotheses,goal,Budget(0,0))
    for mask in 0:255
        bits=[mask&(1<<i)!=0 for i in 0:7]
        if all(f->evaluate(f,bits),ctx)&&!evaluate(target,bits);return (classicallyValid=false,counterexample=bits,testedAssignments=mask+1);end
    end
    (classicallyValid=true,counterexample=nothing,testedAssignments=256)
end
end
