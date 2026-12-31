"""Independent table/diagram oracle using exact categorical obligations."""
from copy import deepcopy
from itertools import product,permutations
from pathlib import Path
import random,sys
def csv(xs):return ','.join('-' if x is None else str(x) for x in xs) or 'E'
def rows(xs):return ';'.join(csv(x) for x in xs) or 'E'
def encode(c):return '~'.join([str(c['objectCount']),rows(c['arrows']),csv(c['identities']),rows(c['composition'])])
def fmap(f):return csv(f['objects'])+'~'+csv(f['arrows'])
def bad(kind,*indices):return 'bad:'+kind+':'+csv(indices)
def qualify(r,prefix):return r if r=='ok' else 'bad:'+prefix+'.'+r[4:]
def table(n,arrows,identity,composition):
    return dict(objectCount=n,arrows=arrows,identities=identity,composition=composition)
def ops(c):return c['arrows'],c['identities'],c['composition']
def check(c):
    a,ids,mat=ops(c);m=len(a);n=c['objectCount']
    for o in range(n):
        i=ids[o]
        if i is None:return bad('identityMissing',o)
        if a[i]!=[o,o]:return bad('identityEndpoint',o,i)
    for g,f in product(range(m),repeat=2):
        t=mat[g][f];can=a[f][1]==a[g][0]
        if can and t is None:return bad('compositionMissing',g,f)
        if not can and t is not None:return bad('compositionUnexpected',g,f,t)
        if can and a[t]!=[a[f][0],a[g][1]]:return bad('compositionEndpoint',g,f,t)
    for f,(x,y) in enumerate(a):
        if mat[ids[y]][f]!=f:return bad('leftIdentity',f,mat[ids[y]][f])
        if mat[f][ids[x]]!=f:return bad('rightIdentity',f,mat[f][ids[x]])
    for h,g,f in product(range(m),repeat=3):
        if a[f][1]==a[g][0] and a[g][1]==a[h][0]:
            l=mat[h][mat[g][f]];r=mat[mat[h][g]][f]
            if l!=r:return bad('associativity',h,g,f,l,r)
    return 'ok'
def fun(c,d,F):
    if check(c)!='ok':return qualify(check(c),'source')
    if check(d)!='ok':return qualify(check(d),'target')
    a,i,m=ops(c);b,j,n=ops(d);o,p=F['objects'],F['arrows']
    for f,(x,y) in enumerate(a):
        if b[p[f]]!=[o[x],o[y]]:return bad('functorEndpoint',f,p[f])
    for x,h in enumerate(i):
        if p[h]!=j[o[x]]:return bad('functorIdentity',x,p[h],j[o[x]])
    for g,f in product(range(len(a)),repeat=2):
        if m[g][f] is not None and p[m[g][f]]!=n[p[g]][p[f]]:return bad('functorComposition',g,f,p[m[g][f]],n[p[g]][p[f]])
    return 'ok'
def natural(c,d,F,G,alpha):
    if check(c)!='ok':return qualify(check(c),'source')
    if check(d)!='ok':return qualify(check(d),'target')
    if fun(c,d,F)!='ok':return qualify(fun(c,d,F),'leftFunctor')
    if fun(c,d,G)!='ok':return qualify(fun(c,d,G),'rightFunctor')
    a,_,_=ops(c);b,ids,n=ops(d)
    for o,q in enumerate(alpha):
        if b[q]!=[F['objects'][o],G['objects'][o]]:return bad('componentEndpoint',o,q)
    for f,(x,y) in enumerate(a):
        l=n[G['arrows'][f]][alpha[x]];r=n[alpha[y]][F['arrows'][f]]
        if l!=r:return bad('naturality',f,l,r)
    inverses=[]
    for q in alpha:
        x,y=b[q];inv=[k for k,(s,t) in enumerate(b) if [s,t]==[y,x] and n[k][q]==ids[x] and n[q][k]==ids[y]]
        if not inv:return 'ok:0:-'
        assert len(inv)==1
        inverses.append(inv[0])
    return 'ok:1:'+csv(inverses)
def paths(c,start,left,right):
    if check(c)!='ok':return qualify(check(c),'category')
    a,i,m=ops(c);out=[]
    for j,path in enumerate((left,right)):
        x=start;h=i[start]
        for k,f in enumerate(path):
            if a[f][0]!=x:return bad('pathNotComposable',j,k,f,x)
            h=m[f][h];x=a[f][1]
        out.append(h)
    l,r=out
    if a[l][1]!=a[r][1]:return bad('pathsNotParallel',l,r,a[l][1],a[r][1])
    if l!=r:return bad('pathsNotEqual',l,r)
    return 'ok:'+str(l)
def cone(c,a,b,p,pa,pb):
    if check(c)!='ok':return qualify(check(c),'category')
    ar,_,m=ops(c)
    if ar[pa]!=[p,a]:return bad('projectionEndpoint',0,pa)
    if ar[pb]!=[p,b]:return bad('projectionEndpoint',1,pb)
    out=[]
    for f,g in product(range(len(ar)),repeat=2):
        x,y=ar[f];z,t=ar[g]
        if y!=a or t!=b or x!=z:continue
        hs=[h for h,(s,q) in enumerate(ar) if (s,q)==(x,p) and m[pa][h]==f and m[pb][h]==g]
        if len(hs)!=1:return bad('productUniqueMediator',x,f,g,len(hs),*hs)
        out.append([x,f,g,hs[0]])
    return 'ok:'+rows(out)
def poset(n,edges):
    a=[[i,j] for i,j in sorted(edges)];idx={tuple(x):k for k,x in enumerate(a)}
    return table(n,a,[idx[(i,i)] for i in range(n)],[[idx[(x,v)] if y==u else None for x,y in a] for u,v in a])
def chain(n):return poset(n,[(i,j) for i in range(n) for j in range(i,n)])
def cyclic(n):return table(1,[[0,0] for _ in range(n)],[0],[[(g+f)%n for f in range(n)] for g in range(n)])
def s3():
    ps=list(permutations(range(3)));idx={p:i for i,p in enumerate(ps)}
    return table(1,[[0,0] for _ in ps],[0],[[idx[tuple(g[f[k]] for k in range(3))] for f in ps] for g in ps]),ps,idx
def finset():
    arrows=[]
    for i,j in product(range(3),repeat=2):
        for f in product(range(j),repeat=i):arrows.append((i,j,f))
    idx={a:k for k,a in enumerate(arrows)}
    return table(3,[[s,t] for s,t,_ in arrows],[idx[(i,i,tuple(range(i)))] for i in range(3)],[[idx[(x,v,tuple(g[f[k]] for k in range(x)))] if y==u else None for x,y,f in arrows] for u,v,g in arrows]),idx
def identity(c):return dict(objects=list(range(c['objectCount'])),arrows=list(range(len(c['arrows']))))
def cases():
    rng=random.Random(186);valid=[chain(n) for n in range(7)]+[cyclic(n) for n in range(1,9)]
    s,ps,idx=s3();valid.append(s);fin,fi=finset();valid.append(fin)
    for _ in range(20):
        n=rng.randint(1,6);edges={(i,i) for i in range(n)}|{(i,j) for i in range(n) for j in range(i+1,n) if rng.random()<.4}
        for k,i,j in product(range(n),repeat=3):
            if (i,k) in edges and (k,j) in edges:edges.add((i,j))
        valid.append(poset(n,edges))
    for c in valid:assert check(c)=='ok';yield 'C|'+encode(c)+'|ok'
    for _ in range(100):
        c=deepcopy(rng.choice(valid[1:]));m=len(c['arrows']);n=c['objectCount'];choice=rng.randrange(3)
        if choice==0:c['identities'][rng.randrange(n)]=rng.choice([None,*range(m)])
        elif choice==1:c['composition'][rng.randrange(m)][rng.randrange(m)]=rng.choice([None,*range(m)])
        else:c['arrows'][rng.randrange(m)]=[rng.randrange(n),rng.randrange(n)]
        yield 'C|'+encode(c)+'|'+check(c)
    for vals in product(range(3),repeat=4):
        c=table(1,[[0,0]]*3,[0],[[0,1,2],[1,vals[0],vals[1]],[2,vals[2],vals[3]]])
        yield 'C|'+encode(c)+'|'+check(c)
    for i,j in [(1,1),(2,2),(3,6),(4,2),(6,3),(5,5)]:
        c,d=cyclic(i),cyclic(j)
        for k in range(j):
            F=dict(objects=[0],arrows=[(k*x)%j for x in range(i)])
            yield '|'.join(['F',encode(c),encode(d),fmap(F),fun(c,d,F)])
            for alpha in range(j):yield '|'.join(['N',encode(c),encode(d),fmap(F),fmap(F),csv([alpha]),natural(c,d,F,F,[alpha])])
    c=cyclic(3);g=(1,2,0);power=[0,idx[g],idx[tuple(g[g[i]] for i in range(3))]];F=dict(objects=[0],arrows=power)
    for alpha in range(6):
        G=dict(objects=[0],arrows=[s['composition'][alpha][s['composition'][f][next(i for i in range(6) if s['composition'][i][alpha]==0 and s['composition'][alpha][i]==0)]] for f in power])
        yield '|'.join(['N',encode(c),encode(s),fmap(F),fmap(G),csv([alpha]),natural(c,s,F,G,[alpha])])
    c=chain(1);d=chain(2);F=dict(objects=[0],arrows=[0]);G=dict(objects=[1],arrows=[2])
    # chain arrow indices (0,0),(0,1),(1,1)
    yield '|'.join(['N',encode(c),encode(d),fmap(F),fmap(G),'1',natural(c,d,F,G,[1])])
    empty=chain(0);F=identity(empty)
    yield '|'.join(['N',encode(empty),encode(empty),fmap(F),fmap(F),'E',natural(empty,empty,F,F,[])])
    for c in [chain(3),chain(5),cyclic(4),s,fin]:
        for _ in range(18):
            start=rng.randrange(c['objectCount']);a=[rng.randrange(len(c['arrows'])) for _ in range(rng.randrange(5))];b=[rng.randrange(len(c['arrows'])) for _ in range(rng.randrange(5))]
            yield '|'.join(['P',encode(c),str(start),csv(a),csv(b),paths(c,start,a,b)])
    for c in [chain(3),chain(5)]:
        ix={tuple(a):k for k,a in enumerate(c['arrows'])}
        for a,b in product(range(c['objectCount']),repeat=2):
            p=min(a,b);args=[a,b,p,ix[p,a],ix[p,b]]
            yield '|'.join(['U',encode(c),csv(args),cone(c,*args)])
    for a,b,p in [(2,1,2),(1,2,2),(2,2,2),(0,2,0)]:
        pa=next(k for k,x in enumerate(fin['arrows']) if x==[p,a]);pb=next(k for k,x in enumerate(fin['arrows']) if x==[p,b]);args=[a,b,p,pa,pb]
        yield '|'.join(['U',encode(fin),csv(args),cone(fin,*args)])
    monoid=table(1,[[0,0],[0,0]],[1],[[0,0],[0,1]])
    args=[0,0,0,0,0];yield '|'.join(['U',encode(monoid),csv(args),cone(monoid,*args)])
if __name__=='__main__':
    target=Path(__file__).resolve().parents[1]/'tests/fixtures/finite-category.txt'
    data='\n'.join(cases())+'\n'
    if '--write' in sys.argv:target.write_text(data)
    else:assert target.read_text()==data
    print(f'{len(data.splitlines())} independent finite category/diagram oracle fixtures')
