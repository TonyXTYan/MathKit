"""Independent exhaustive integer cut oracle and residual trace validation."""
from pathlib import Path
from collections import deque
from itertools import product
import random,sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import network_flow as runtime
def exhaustive_cut(n,e,s,t):
    others=[i for i in range(n) if i not in [s,t]]
    best=None;cuts=[]
    for bits in product([False,True],repeat=len(others)):
        side={s}|{u for u,b in zip(others,bits) if b}
        cap=sum(c for u,v,c in e if u in side and v not in side)
        if best is None or cap<best:best=cap;cuts=[side]
        elif cap==best:cuts.append(side)
    return best,cuts
def residual_adjacency(n,e,f):
    adj=[[] for _ in range(n)]
    for i,(u,v,c) in enumerate(e):
        if c>f[i]:adj[u].append((v,i,1,c-f[i]))
        if f[i]>0:adj[v].append((u,i,-1,f[i]))
    return adj
def distances(adj,s):
    d={s:0};q=deque([s])
    while q:
        u=q.popleft()
        for v,_,_,_ in adj[u]:
            if v not in d:d[v]=d[u]+1;q.append(v)
    return d
def balance(n,e,f):
    b=[sum(z for (u,v,c),z in zip(e,f) if u==j)-sum(z for (u,v,c),z in zip(e,f) if v==j) for j in range(n)]
    return b
def validate(n,e,s,t,r):
    best,cuts=exhaustive_cut(n,e,s,t);assert r['value']==best and set(r['sourceSide']) in cuts
    f=[0]*len(e);value=0
    for step in r['augmentations']:
        path=step['path'];ids=step['edgeIds'];dirs=step['directions'];delta=step['bottleneck']
        assert path[0]==s and path[-1]==t and len(set(path))==len(path)==len(ids)+1==len(dirs)+1
        adj=residual_adjacency(n,e,f);d=distances(adj,s);assert d[t]==len(ids)
        residual=[]
        for j,(i,sign) in enumerate(zip(ids,dirs)):
            v=path[j+1];u=path[j]
            candidates=[c for vv,ii,ss,c in adj[u] if (vv,ii,ss)==(v,i,sign)]
            assert len(candidates)==1;residual.append(candidates[0])
        assert delta==min(residual)>0
        for i,sign in zip(ids,dirs):f[i]+=sign*delta
        value+=delta
        assert all(0<=z<=c for z,(_,_,c) in zip(f,e))
        assert balance(n,e,f)==[value if j==s else -value if j==t else 0 for j in range(n)]
    assert f==r['flows'] and value==best
    side=set(distances(residual_adjacency(n,e,f),s));assert t not in side and side==set(r['sourceSide'])
    ids=[i for i,(u,v,c) in enumerate(e) if u in side and v not in side]
    assert ids==r['cutEdges'] and sum(e[i][2] for i in ids)==r['cutCapacity']==best
    assert runtime.verify_max_flow_certificate(n,e,s,t,f,r['sourceSide'],value)
    # Every minimum cut (including alternate optima) certifies this optimum.
    for cut in cuts:assert runtime.verify_max_flow_certificate(n,e,s,t,f,sorted(cut),value)
    assert not runtime.verify_max_flow_certificate(n,e,s,t,f,r['sourceSide'],value+1)
    return len(cuts),sum(-1 in x['directions'] for x in r['augmentations'])
def csv(a):return ','.join(map(str,a)) or '-'
def flat(a):return csv([x for row in a for x in row])
def encode_aug(a):return '/'.join('~'.join([csv(x['path']),csv(x['edgeIds']),csv(x['directions']),str(x['bottleneck'])]) for x in a) or '-'
def generate():
    rng=random.Random(135)
    cases=[(2,[],0,1),(2,[[0,1,0]],0,1),(2,[[0,1,16]]*32,0,1),
        (2,[[0,1,3],[0,1,5],[1,0,16]],0,1),
        (6,[[0,1,1],[0,2,1],[1,3,1],[1,4,1],[2,3,1],[3,5,1],[4,5,1]],0,5),
        (4,[[0,1,4],[2,3,4],[1,0,3]],0,3),
        (3,[[2,0,8],[0,1,4],[1,2,9],[2,1,1]],2,1)]
    for _ in range(180):
        n=rng.randint(2,10);s,t=rng.sample(range(n),2);e=[]
        for _ in range(rng.randrange(33)):
            u,v=rng.sample(range(n),2);e.append([u,v,rng.randint(0,16)])
        cases.append((n,e,s,t))
    lines=[];allcuts=0;reverse=0
    for idx,(n,e,s,t) in enumerate(cases):
        r=runtime.max_flow_certificate(n,e,s,t);nc,nr=validate(n,e,s,t,r);allcuts+=nc;reverse+=nr
        if idx<130 or nr:
            lines.append('|'.join([csv([n,s,t]),flat(e),csv(r['flows']),csv([r['value'],r['cutCapacity']]),csv(r['sourceSide']),csv(r['cutEdges']),encode_aug(r['augmentations'])]))
    assert reverse>0
    print('independent exhaustive cut cases',len(cases),'optimal cuts verified',allcuts,'reverse augmentations',reverse,'shared fixtures',len(lines))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':Path('tests/fixtures/network-flow.txt').write_text(generate())
