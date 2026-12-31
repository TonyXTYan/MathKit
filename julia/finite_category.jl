module FiniteCategoryBackend
export check_finite_category,check_finite_functor,check_finite_naturality,check_parallel_paths,check_finite_product_cone
function countint(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"));Int64(x)
end
function arr(x,lo,hi)
    (x isa AbstractVector||x isa Tuple)&&lo<=length(x)<=hi||throw(ArgumentError("array shape"));collect(x)
end
field(c,k)=hasproperty(c,k) ? getproperty(c,k) : throw(ArgumentError("schema"))
success()=(valid=true,witness=nothing)
fail(kind,indices...)=(valid=false,witness=(kind=kind,indices=Int64[indices...]))
prefix(r,name)=r.valid ? r : fail(name*"."*r.witness.kind,r.witness.indices...)
function category(c)
    n=countint(field(c,:objectCount),0,8)
    arrows=[[countint(x,0,n-1) for x in arr(a,2,2)] for a in arr(field(c,:arrows),0,32)];m=length(arrows)
    optional(x)=x===nothing ? nothing : countint(x,0,m-1)
    ids=optional.(arr(field(c,:identities),n,n))
    composition=[optional.(arr(row,m,m)) for row in arr(field(c,:composition),m,m)]
    (n=n,m=m,arrows=arrows,identities=ids,composition=composition)
end
src(c,f)=c.arrows[f+1][1]
tgt(c,f)=c.arrows[f+1][2]
comp(c,g,f)=c.composition[g+1][f+1]
composable(c,g,f)=tgt(c,f)==src(c,g)
id(c,o)=c.identities[o+1]
function valid_category(c)
    for o in 0:c.n-1
        f=id(c,o);f===nothing&&return fail("identityMissing",o)
        (src(c,f)!=o||tgt(c,f)!=o)&&return fail("identityEndpoint",o,f)
    end
    for g in 0:c.m-1,f in 0:c.m-1
        h=comp(c,g,f);can=composable(c,g,f)
        can&&h===nothing&&return fail("compositionMissing",g,f)
        !can&&h!==nothing&&return fail("compositionUnexpected",g,f,h)
        can&&(src(c,h)!=src(c,f)||tgt(c,h)!=tgt(c,g))&&return fail("compositionEndpoint",g,f,h)
    end
    for f in 0:c.m-1
        left=comp(c,id(c,tgt(c,f)),f);right=comp(c,f,id(c,src(c,f)))
        left!=f&&return fail("leftIdentity",f,left)
        right!=f&&return fail("rightIdentity",f,right)
    end
    for h in 0:c.m-1,g in 0:c.m-1
        composable(c,h,g)||continue
        for f in 0:c.m-1
            composable(c,g,f)||continue
            left=comp(c,h,comp(c,g,f));right=comp(c,comp(c,h,g),f)
            left!=right&&return fail("associativity",h,g,f,left,right)
        end
    end
    success()
end
check_finite_category(c)=valid_category(category(c))
function maps(c,d,F)
    (objects=[countint(x,0,d.n-1) for x in arr(field(F,:objects),c.n,c.n)],arrows=[countint(x,0,d.m-1) for x in arr(field(F,:arrows),c.m,c.m)])
end
function valid_functor(c,d,F)
    o=F.objects;a=F.arrows
    for f in 0:c.m-1
        (src(d,a[f+1])!=o[src(c,f)+1]||tgt(d,a[f+1])!=o[tgt(c,f)+1])&&return fail("functorEndpoint",f,a[f+1])
    end
    for x in 0:c.n-1
        actual=a[id(c,x)+1];expected=id(d,o[x+1]);actual!=expected&&return fail("functorIdentity",x,actual,expected)
    end
    for g in 0:c.m-1,f in 0:c.m-1
        if composable(c,g,f)
            actual=a[comp(c,g,f)+1];expected=comp(d,a[g+1],a[f+1]);actual!=expected&&return fail("functorComposition",g,f,actual,expected)
        end
    end
    success()
end
function pair(c0,d0)
    c=category(c0);d=category(d0);s=valid_category(c);s.valid||return c,d,prefix(s,"source")
    t=valid_category(d);t.valid||return c,d,prefix(t,"target")
    c,d,success()
end
function check_finite_functor(c0,d0,F)
    c,d,r=pair(c0,d0);r.valid||return r
    valid_functor(c,d,maps(c,d,F))
end
function check_finite_naturality(c0,d0,F0,G0,components)
    c,d,r=pair(c0,d0);r.valid||return r
    F=maps(c,d,F0);G=maps(c,d,G0);f=valid_functor(c,d,F);g=valid_functor(c,d,G)
    f.valid||return prefix(f,"leftFunctor");g.valid||return prefix(g,"rightFunctor")
    alpha=[countint(x,0,d.m-1) for x in arr(components,c.n,c.n)]
    for o in 0:c.n-1
        a=alpha[o+1];(src(d,a)!=F.objects[o+1]||tgt(d,a)!=G.objects[o+1])&&return fail("componentEndpoint",o,a)
    end
    for i in 0:c.m-1
        left=comp(d,G.arrows[i+1],alpha[src(c,i)+1]);right=comp(d,alpha[tgt(c,i)+1],F.arrows[i+1])
        left!=right&&return fail("naturality",i,left,right)
    end
    inverses=Union{Nothing,Int64}[]
    for a in alpha
        found=nothing
        for b in 0:d.m-1
            if src(d,b)==tgt(d,a)&&tgt(d,b)==src(d,a)&&comp(d,b,a)==id(d,src(d,a))&&comp(d,a,b)==id(d,tgt(d,a));found=b;break;end
        end
        push!(inverses,found)
    end
    iso=all(x->x!==nothing,inverses)
    (success()...,isNaturalIsomorphism=iso,componentInverses=iso ? Int64[x for x in inverses] : nothing)
end
function check_parallel_paths(c0,start,left,right)
    c=category(c0);r=valid_category(c);r.valid||return prefix(r,"category")
    start=countint(start,0,c.n-1);paths=[[countint(x,0,c.m-1) for x in arr(p,0,64)] for p in (left,right)];composites=Int64[]
    for (ii,p) in enumerate(paths)
        at=start;h=id(c,start)
        for (kk,f) in enumerate(p)
            src(c,f)==at||return fail("pathNotComposable",ii-1,kk-1,f,at)
            h=comp(c,f,h);at=tgt(c,f)
        end
        push!(composites,h)
    end
    l,q=composites;tgt(c,l)!=tgt(c,q)&&return fail("pathsNotParallel",l,q,tgt(c,l),tgt(c,q));l!=q&&return fail("pathsNotEqual",l,q)
    (success()...,composite=l)
end
function check_finite_product_cone(c0,a,b,p,pA,pB)
    c=category(c0);r=valid_category(c);r.valid||return prefix(r,"category")
    a,b,p=[countint(x,0,c.n-1) for x in (a,b,p)];pA,pB=[countint(x,0,c.m-1) for x in (pA,pB)]
    (src(c,pA)!=p||tgt(c,pA)!=a)&&return fail("projectionEndpoint",0,pA)
    (src(c,pB)!=p||tgt(c,pB)!=b)&&return fail("projectionEndpoint",1,pB)
    mediators=Vector{Vector{Int64}}()
    for f in 0:c.m-1
        tgt(c,f)==a||continue
        for g in 0:c.m-1
            tgt(c,g)==b&&src(c,f)==src(c,g)||continue
            x=src(c,f);can=[h for h in 0:c.m-1 if src(c,h)==x&&tgt(c,h)==p&&comp(c,pA,h)==f&&comp(c,pB,h)==g]
            length(can)==1||return fail("productUniqueMediator",x,f,g,length(can),can...)
            push!(mediators,[x,f,g,can[1]])
        end
    end
    (success()...,mediators=mediators)
end
end
