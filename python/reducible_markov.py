"""Bounded exact integer-weight reducible Markov chains, explicit #101 RREF."""
from fractions import Fraction as Q
from math import gcd,lcm
from .exact_linear import exact_linear_system
def integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError('bounded nonnegative integer')
    return x
def read(weights,initial):
    if not isinstance(weights,(list,tuple)):raise ValueError('matrix shape')
    n=integer(len(weights),1,6);W=[]
    for r in weights:
        if not isinstance(r,(list,tuple)) or len(r)!=n:raise ValueError('square matrix shape')
        W.append([integer(x,0,16) for x in r])
    sums=list(map(sum,W))
    if any(s==0 for s in sums):raise ValueError('zero transition row')
    if initial is None:initial=[1]*n
    if not isinstance(initial,(list,tuple)) or len(initial)!=n:raise ValueError('initial shape')
    mu=[integer(x,0,16) for x in initial];ms=sum(mu)
    if ms==0:raise ValueError('zero initial weight')
    return n,W,sums,ms,[Q(x,ms) for x in mu],[[Q(x,sums[i]) for x in r] for i,r in enumerate(W)]
def topology(W):
    n=len(W);reach=[[i==j or w>0 for j,w in enumerate(r)] for i,r in enumerate(W)]
    for k in range(n):
        for i in range(n):
            for j in range(n):reach[i][j]=reach[i][j] or reach[i][k] and reach[k][j]
    paths=[]
    for i in range(n):
        row=[None]*n;queue=[i];row[i]=[i]
        for u in queue:
            for v,w in enumerate(W[u]):
                if w>0 and row[v] is None:row[v]=row[u]+[v];queue.append(v)
        if [(p is not None) for p in row]!=reach[i]:raise ArithmeticError('reachability witness mismatch')
        paths.append(row)
    seen=set();classes=[]
    for i in range(n):
        if i in seen:continue
        states=[j for j in range(n) if reach[i][j] and reach[j][i]];seen.update(states);st=set(states);closed=all(w==0 or j in st for u in states for j,w in enumerate(W[u]));period=None
        if closed:
            period=0
            for u in states:
                for v in states:
                    if W[u][v]>0:period=gcd(period,len(paths[i][u])+1-len(paths[i][v]))
            if period<1:raise ArithmeticError('period certificate')
        classes.append(dict(states=states,closed=closed,period=period))
    return dict(reachability=reach,paths=paths,classes=classes,closedClassIndices=[i for i,c in enumerate(classes) if c['closed']],transientStates=sorted(j for c in classes if not c['closed'] for j in c['states']))
def stationary(P,v):return all(x>=0 for x in v) and sum(v)==1 and all(x==sum(w*P[i][j] for i,w in enumerate(v)) for j,x in enumerate(v))
def unique(A,b):
    s=exact_linear_system(A,b)
    if s['rank']!=len(A) or s['particular'] is None or s['kernel']:raise ArithmeticError('exact system not uniquely soluble')
    return list(map(Q,s['particular']))
def reducible_markov(weights,initial_weights=None):
    n,W,sums,ms,mu,P=read(weights,initial_weights);top=topology(W);closed=[top['classes'][i] for i in top['closedClassIndices']];tr=top['transientStates'];C=len(closed);count=0;basis=[]
    for c in closed:
        states=c['states'];m=len(states);A=[[sums[j] if r==m-1 else W[j][i]-(sums[i] if i==j else 0) for j in states] for r,i in enumerate(states)];v=unique(A,[int(i==m-1) for i in range(m)]);count+=1
        pi=[Q(0)]*n
        for i,w in zip(states,v):pi[i]=sums[i]*w
        if not stationary(P,pi) or any(pi[i]<=0 for i in states):raise ArithmeticError('stationary certificate failed')
        basis.append(pi)
    H=[[Q(0)]*C for _ in range(n)];time=[Q(0)]*n
    for j,c in enumerate(closed):
        for i in c['states']:H[i][j]=Q(1)
    if tr:
        A=[[(sums[i] if i==j else 0)-W[i][j] for j in tr] for i in tr]
        for j,c in enumerate(closed):
            x=unique(A,[sum(W[i][v] for v in c['states']) for i in tr]);count+=1
            for i,v in zip(tr,x):H[i][j]=v
        x=unique(A,[sums[i] for i in tr]);count+=1
        for i,v in zip(tr,x):time[i]=v
    if any(any(x<0 for x in row) or sum(row)!=1 for row in H):raise ArithmeticError('absorption mass certificate failed')
    for i in range(n):
        for j,c in enumerate(closed):
            if sums[i]*H[i][j]!=sum(w*H[v][j] for v,w in enumerate(W[i])):raise ArithmeticError('absorption harmonic certificate failed')
            if (H[i][j]>0)!=top['reachability'][i][c['states'][0]]:raise ArithmeticError('absorption reachability certificate failed')
    if any(v<0 for v in time) or any(time[i]!=0 for c in closed for i in c['states']):raise ArithmeticError('hitting time boundary certificate failed')
    for i in tr:
        if sums[i]*time[i]-sum(w*time[j] for j,w in enumerate(W[i]))!=sums[i]:raise ArithmeticError('hitting time residual certificate failed')
    alpha=[sum(mu[i]*H[i][j] for i in range(n)) for j in range(C)];mix=[sum(alpha[j]*basis[j][i] for j in range(C)) for i in range(n)]
    if any(x<0 for x in alpha) or sum(alpha)!=1 or not stationary(P,mix):raise ArithmeticError('stationary mixture certificate failed')
    return dict(top,transition=[list(map(str,r)) for r in P],initialDistribution=list(map(str,mu)),stationaryBasis=[list(map(str,r)) for r in basis],absorption=[list(map(str,r)) for r in H],expectedStepsToClosed=list(map(str,time)),classWeights=list(map(str,alpha)),stationaryMixture=list(map(str,mix)),pointwiseConvergenceGuaranteed=all(a==0 or c['period']==1 for a,c in zip(alpha,closed)),solveCount=count,certificateValid=True)
def absorbing_walk(states,left,right,start):
    states=integer(states,2,6);left=integer(left,1,16);right=integer(right,1,16);start=integer(start,0,states-1)
    W=[[0]*states for _ in range(states)];W[0][0]=1;W[-1][-1]=1
    for i in range(1,states-1):W[i][i-1]=left;W[i][i+1]=right
    return reducible_markov(W,[int(i==start) for i in range(states)])
def exact_markov_prefix(weights,initial_weights,steps):
    n,W,sums,ms,mu,P=read(weights,initial_weights);steps=integer(steps,1,8);L=lcm(*sums)
    if ms*L**steps*steps>2**110:raise ValueError('exact prefix rational capacity')
    states=[mu]
    for _ in range(steps):
        prev=states[-1];u=[sum(prev[i]*P[i][j] for i in range(n)) for j in range(n)]
        if any(x<0 for x in u) or sum(u)!=1:raise ArithmeticError('prefix mass certificate failed')
        states.append(u)
    def mean(rows):return [str(sum(r[j] for r in rows)/len(rows)) for j in range(n)]
    return dict(distributions=[list(map(str,r)) for r in states],cesaroAverage=mean(states[:-1]),postStepAverage=mean(states[1:]),steps=steps,commonRowDenominator=str(L),certificateValid=True)
