"""Bounded smooth real expression DAG. See docs/smooth-ad-graph.md."""
from math import isfinite,sin,cos,exp,log,sqrt
MAX=1e100;MIN=1e-250
def scalar(x):
    if type(x) not in (int,float) or not -MAX<=x<=MAX or not isfinite(x):raise ValueError('Unresolved numeric range')
    v=float(x)
    if x!=0 and (v==0 or abs(v)<MIN):raise ValueError('Unresolved numeric range')
    return v if v else 0.
def idx(x,l,h):
    if type(x) is not int or not l<=x<=h:raise ValueError('Invalid graph integer')
    return x
def vec(x,l,h):
    if not isinstance(x,(list,tuple)) or not l<=len(x)<=h:raise ValueError('Invalid vector shape')
    return [scalar(t) for t in x]
def total(a):
    s=c=0.
    for v in a:
        t=s+v;c+=(s-t)+v if abs(s)>=abs(v) else (v-t)+s;s=t
    return scalar(s+c)
def mul(*a):
    if any(x==0 for x in a):return 0.
    v=1.
    for x in a:
        v*=x
        if v==0:raise ValueError('Underflow')
        v=scalar(v)
    return v
def div(a,b):
    if b==0:raise ValueError('Division by zero')
    x=a/b
    if a!=0 and x==0:raise ValueError('Underflow')
    return scalar(x)
def power(a,n):
    if n==0:return 1.
    if a==0 and n<0:raise ValueError('Power singularity')
    try:v=a**n
    except OverflowError:raise ValueError('Unresolved numeric range') from None
    if a!=0 and v==0:raise ValueError('Underflow')
    return scalar(v)
BINARY=(2,3,4,6)
def graph(nodes,n):
    if not isinstance(nodes,(list,tuple)) or not 1<=len(nodes)<=128:raise ValueError('Invalid graph size')
    rows=[]
    for i,row in enumerate(nodes):
        if not isinstance(row,(list,tuple)) or len(row)!=3:raise ValueError('Invalid node')
        op,a,b=row;idx(op,0,12)
        if op==0:a=scalar(a);idx(b,0,0)
        elif op==1:idx(a,0,n-1);idx(b,0,0)
        else:
            idx(a,0,i-1)
            if op in BINARY:idx(b,0,i-1)
            elif op==12:idx(b,-8,8)
            else:idx(b,0,0)
        rows.append((op,a,b))
    return rows
def local(op,a,b,k):
    if op==2:return total([a,b]),1,1,0,0,0
    if op==3:return total([a,-b]),1,-1,0,0,0
    if op==4:return mul(a,b),b,a,0,1,0
    if op==5:return -a,-1,0,0,0,0
    if op==6:
        y=div(a,b);p=div(1,b);q=-div(y,b);h=-div(p,b)
        return y,p,q,0,h,-div(mul(2,q),b)
    if op in (7,8):
        if abs(a)>2**20:raise ValueError('Trig argument outside range')
        s,c=scalar(sin(a)),scalar(cos(a))
        return (s,c,0,-s,0,0) if op==7 else (c,-s,0,-c,0,0)
    if op==9:
        if abs(a)>230:raise ValueError('Exp argument outside range')
        e=scalar(exp(a));return e,e,0,e,0,0
    if op==10:
        if not a>0:raise ValueError('Log domain')
        p=div(1,a);return scalar(log(a)),p,0,-mul(p,p),0,0
    if op==11:
        if not a>0:raise ValueError('Sqrt derivative domain')
        y=scalar(sqrt(a));p=div(.5,y);return y,p,0,-div(mul(.5,p),a),0,0
    if op==12:
        y=power(a,k);p=0 if k==0 else mul(k,power(a,k-1));h=0 if k in (0,1) else mul(k*(k-1),power(a,k-2))
        return y,p,0,h,0,0
    raise ValueError('Invalid operator')
def smooth_graph(nodes,inputs,outputs,direction,weights):
    x=vec(inputs,1,16);v=vec(direction,len(x),len(x));g=graph(nodes,len(x))
    if not isinstance(outputs,(list,tuple)) or not 1<=len(outputs)<=16:raise ValueError('Invalid output list')
    out=[idx(j,0,len(g)-1) for j in outputs];w=vec(weights,len(out),len(out))
    values=[];tangent=[];second=[];locals=[]
    for op,a,b in g:
        if op<2:
            values.append(a if op==0 else x[a]);tangent.append(0. if op==0 else v[a]);second.append(0.);locals.append(None);continue
        j=b if op in BINARY else a
        z=local(op,values[a],values[j],b);y,p,q,h,k,l=z;u,r=tangent[a],tangent[j]
        values.append(y);tangent.append(total([mul(p,u),mul(q,r)]))
        second.append(total([mul(p,second[a]),mul(q,second[j]),mul(h,u,u),mul(2,k,u,r),mul(l,r,r)]));locals.append(z)
    pending=[[] for _ in g];dpending=[[] for _ in g];ip=[[] for _ in x];dip=[[] for _ in x]
    for j,t in zip(out,w):pending[j].append(t)
    adjoints=[0.]*len(g);tangent_adjoints=adjoints.copy()
    for i in range(len(g)-1,-1,-1):
        d,dd=total(pending[i]),total(dpending[i]);adjoints[i]=d;tangent_adjoints[i]=dd;op,a,b=g[i]
        if op==0:continue
        if op==1:ip[a].append(d);dip[a].append(dd);continue
        _,p,q,h,k,l=locals[i];binary=op in BINARY;j=b if binary else a;u,r=tangent[a],tangent[j]
        pending[a].append(mul(d,p));dpending[a].extend([mul(dd,p),mul(d,h,u),mul(d,k,r)])
        if binary:pending[b].append(mul(d,q));dpending[b].extend([mul(dd,q),mul(d,k,u),mul(d,l,r)])
    ov=[values[j] for j in out];jvp=[tangent[j] for j in out];ds=[second[j] for j in out]
    return dict(values=values,tangent=tangent,second=second,adjoints=adjoints,tangentAdjoints=tangent_adjoints,outputValues=ov,jvp=jvp,
        directionalSecond=ds,vjp=list(map(total,ip)),hvp=list(map(total,dip)),weightedValue=total([mul(y,z) for y,z in zip(ov,w)]),
        weightedDirectionalSecond=total([mul(y,z) for y,z in zip(ds,w)]))
