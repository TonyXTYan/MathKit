"""Bounded complete finite category tables; composition[g][f] is g∘f."""
def count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def array(x,lo,hi):
    if not isinstance(x,(list,tuple)) or not lo<=len(x)<=hi:raise ValueError("array shape")
    return list(x)
def field(c,k):
    if not isinstance(c,dict):raise ValueError("schema")
    return c.get(k)
def success():return dict(valid=True,witness=None)
def fail(kind,*indices):return dict(valid=False,witness=dict(kind=kind,indices=list(indices)))
def prefix(r,name):return r if r["valid"] else fail(name+"."+r["witness"]["kind"],*r["witness"]["indices"])
def category(c):
    n=count(field(c,"objectCount"),0,8);arrows=[[count(x,0,n-1) for x in array(a,2,2)] for a in array(field(c,"arrows"),0,32)];m=len(arrows)
    def optional(x):return None if x is None else count(x,0,m-1)
    identities=[optional(x) for x in array(field(c,"identities"),n,n)]
    composition=[[optional(x) for x in array(row,m,m)] for row in array(field(c,"composition"),m,m)]
    return dict(n=n,m=m,arrows=arrows,identities=identities,composition=composition)
def src(c,f):return c["arrows"][f][0]
def tgt(c,f):return c["arrows"][f][1]
def comp(c,g,f):return c["composition"][g][f]
def composable(c,g,f):return tgt(c,f)==src(c,g)
def valid_category(c):
    n,m,id=c["n"],c["m"],c["identities"]
    for o,f in enumerate(id):
        if f is None:return fail("identityMissing",o)
        if src(c,f)!=o or tgt(c,f)!=o:return fail("identityEndpoint",o,f)
    for g in range(m):
        for f in range(m):
            h=comp(c,g,f);can=composable(c,g,f)
            if can and h is None:return fail("compositionMissing",g,f)
            if not can and h is not None:return fail("compositionUnexpected",g,f,h)
            if can and (src(c,h)!=src(c,f) or tgt(c,h)!=tgt(c,g)):return fail("compositionEndpoint",g,f,h)
    for f in range(m):
        left=comp(c,id[tgt(c,f)],f);right=comp(c,f,id[src(c,f)])
        if left!=f:return fail("leftIdentity",f,left)
        if right!=f:return fail("rightIdentity",f,right)
    for h in range(m):
        for g in range(m):
            if not composable(c,h,g):continue
            for f in range(m):
                if not composable(c,g,f):continue
                left=comp(c,h,comp(c,g,f));right=comp(c,comp(c,h,g),f)
                if left!=right:return fail("associativity",h,g,f,left,right)
    return success()
def check_finite_category(c):return valid_category(category(c))
def maps(c,d,F):
    return dict(objects=[count(x,0,d["n"]-1) for x in array(field(F,"objects"),c["n"],c["n"])],arrows=[count(x,0,d["m"]-1) for x in array(field(F,"arrows"),c["m"],c["m"])])
def valid_functor(c,d,F):
    o,a=F["objects"],F["arrows"]
    for f in range(c["m"]):
        if src(d,a[f])!=o[src(c,f)] or tgt(d,a[f])!=o[tgt(c,f)]:return fail("functorEndpoint",f,a[f])
    for x in range(c["n"]):
        actual=a[c["identities"][x]];expected=d["identities"][o[x]]
        if actual!=expected:return fail("functorIdentity",x,actual,expected)
    for g in range(c["m"]):
        for f in range(c["m"]):
            if composable(c,g,f):
                actual=a[comp(c,g,f)];expected=comp(d,a[g],a[f])
                if actual!=expected:return fail("functorComposition",g,f,actual,expected)
    return success()
def pair(c0,d0):
    c,d=category(c0),category(d0);s=valid_category(c)
    if not s["valid"]:return c,d,prefix(s,"source")
    t=valid_category(d)
    if not t["valid"]:return c,d,prefix(t,"target")
    return c,d,success()
def check_finite_functor(source,target,F):
    c,d,r=pair(source,target)
    return r if not r["valid"] else valid_functor(c,d,maps(c,d,F))
def check_finite_naturality(source,target,F0,G0,components):
    c,d,r=pair(source,target)
    if not r["valid"]:return r
    F,G=maps(c,d,F0),maps(c,d,G0);f,g=valid_functor(c,d,F),valid_functor(c,d,G)
    if not f["valid"]:return prefix(f,"leftFunctor")
    if not g["valid"]:return prefix(g,"rightFunctor")
    alpha=[count(x,0,d["m"]-1) for x in array(components,c["n"],c["n"])]
    for o,a in enumerate(alpha):
        if src(d,a)!=F["objects"][o] or tgt(d,a)!=G["objects"][o]:return fail("componentEndpoint",o,a)
    for i in range(c["m"]):
        left=comp(d,G["arrows"][i],alpha[src(c,i)]);right=comp(d,alpha[tgt(c,i)],F["arrows"][i])
        if left!=right:return fail("naturality",i,left,right)
    inverses=[]
    for a in alpha:
        inverses.append(next((b for b in range(d["m"]) if src(d,b)==tgt(d,a) and tgt(d,b)==src(d,a) and comp(d,b,a)==d["identities"][src(d,a)] and comp(d,a,b)==d["identities"][tgt(d,a)]),None))
    iso=all(x is not None for x in inverses)
    return dict(**success(),isNaturalIsomorphism=iso,componentInverses=inverses if iso else None)
def check_parallel_paths(c0,start,left,right):
    c=category(c0);r=valid_category(c)
    if not r["valid"]:return prefix(r,"category")
    start=count(start,0,c["n"]-1);paths=[[count(x,0,c["m"]-1) for x in array(p,0,64)] for p in (left,right)];composites=[]
    for i,p in enumerate(paths):
        at=start;h=c["identities"][start]
        for k,f in enumerate(p):
            if src(c,f)!=at:return fail("pathNotComposable",i,k,f,at)
            h=comp(c,f,h);at=tgt(c,f)
        composites.append(h)
    l,q=composites
    if tgt(c,l)!=tgt(c,q):return fail("pathsNotParallel",l,q,tgt(c,l),tgt(c,q))
    if l!=q:return fail("pathsNotEqual",l,q)
    return dict(**success(),composite=l)
def check_finite_product_cone(c0,a,b,p,pA,pB):
    c=category(c0);r=valid_category(c)
    if not r["valid"]:return prefix(r,"category")
    a,b,p=[count(x,0,c["n"]-1) for x in (a,b,p)];pA,pB=[count(x,0,c["m"]-1) for x in (pA,pB)]
    if src(c,pA)!=p or tgt(c,pA)!=a:return fail("projectionEndpoint",0,pA)
    if src(c,pB)!=p or tgt(c,pB)!=b:return fail("projectionEndpoint",1,pB)
    mediators=[]
    for f in range(c["m"]):
        if tgt(c,f)!=a:continue
        for g in range(c["m"]):
            if tgt(c,g)!=b or src(c,f)!=src(c,g):continue
            x=src(c,f)
            candidates=[h for h in range(c["m"]) if src(c,h)==x and tgt(c,h)==p and comp(c,pA,h)==f and comp(c,pB,h)==g]
            if len(candidates)!=1:return fail("productUniqueMediator",x,f,g,len(candidates),*candidates)
            mediators.append([x,f,g,candidates[0]])
    return dict(**success(),mediators=mediators)
