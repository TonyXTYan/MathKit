"""Bounded structured triangular P1 finite elements, explicit #142 LU reuse."""
import math
from pivoted_factorizations import solve_pivoted_lu
EPS=2.0**-52
def bounded(x,a,b):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or x<a or x>b:raise ValueError('numeric domain')
    x=float(x)
    if not math.isfinite(x):raise ValueError('numeric domain')
    return x
def integer(x,a,b):
    x=bounded(x,a,b)
    if x!=int(x):raise ValueError('integer domain')
    return int(x)
def amp(x):
    x=bounded(x,-1e100,1e100)
    if x!=0 and abs(x)<1e-100:raise ValueError('amplitude under resolution')
    return x
def vec(a,n,check):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError('vector shape')
    return [check(x) for x in a]
def two(a,b):
    s=a+b;v=s-a
    return [s,(a-(s-v))+(b-v)]
def prod(a,b):
    p=a*b
    if not math.isfinite(p):raise ValueError('arithmetic')
    if a==0 or b==0:return [0.,0.]
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]
def summ(a):return math.fsum(a)
def norm(a):return max(map(abs,a),default=0.)
def geo(nx,ny,Lx,Ly,tensor,orientation):
    nx=integer(nx,2,10);ny=integer(ny,2,10);Lx=bounded(Lx,.25,4);Ly=bounded(Ly,.25,4);orientation=integer(orientation,0,2)
    a,b,c=vec(tensor,3,lambda x:bounded(x,-8,8))
    if a<.125 or c<.125 or summ(prod(a,c)+prod(-b,b))<=1e-6*a*c:raise ValueError('SPD domain')
    hx=Lx/nx;hy=Ly/ny;area=hx*hy/2;n=(nx+1)*(ny+1);nodes=[];free=[];triangles=[];local=[]
    for j in range(ny+1):
        for i in range(nx+1):
            nodes.append([i*Lx/nx,j*Ly/ny])
            if 0<i<nx and 0<j<ny:free.append(j*(nx+1)+i)
    K=[[0.]*n for _ in range(n)]
    for j in range(ny):
        for i in range(nx):
            p=j*(nx+1)+i;q=p+1;r=p+nx+1;s=r+1
            flip=orientation==1 or (orientation==2 and (i+j)%2==1)
            for ids in ([[p,q,r],[q,s,r]] if flip else [[p,q,s],[p,s,r]]):
                xy=[(k%(nx+1),k//(nx+1)) for k in ids]
                g=[[(xy[(k+1)%3][1]-xy[(k+2)%3][1])/hx,(xy[(k+2)%3][0]-xy[(k+1)%3][0])/hy] for k in range(3)]
                ke=[[0.]*3 for _ in range(3)]
                for u in range(3):
                    for v in range(u+1,3):
                        x,y=g[u];z,w=g[v];val=area*summ([a*x*z,b*x*w,b*y*z,c*y*w]);ke[u][v]=ke[v][u]=val
                        K[ids[u]][ids[v]]=K[ids[v]][ids[u]]=summ([K[ids[u]][ids[v]],val])
                for u in range(3):ke[u][u]=-summ(ke[u])
                triangles.append(ids);local.append(dict(nodes=ids,area=area,gradients=g,stiffness=ke))
    for i in range(n):K[i][i]=-summ(K[i])
    return dict(nx=nx,ny=ny,Lx=Lx,Ly=Ly,n=n,nodes=nodes,free=free,triangles=triangles,local=local,K=K,area=area)
def fem2d_assemble(nx,ny,Lx,Ly,tensor,source,orientation=0):
    g=geo(nx,ny,Lx,Ly,tensor,orientation);f=vec(source,g['n'],amp);terms=[[] for _ in f];local_load=[]
    for ids in g['triangles']:
        row=[]
        for i in ids:
            t=[p for j in ids for p in prod(2 if i==j else 1,f[j])];terms[i].extend(t);row.append(g['area']*summ(t)/12)
        local_load.append(row)
    return dict(g,source=f,load=[g['area']*summ(t)/12 for t in terms],localLoad=local_load)
def action(K,u):
    return [summ(p for j,v in enumerate(r) if j!=i and v!=0 for q in two(u[j],-u[i]) for p in prod(v,q)) for i,r in enumerate(K)]
def affine(g,b):
    a,p,q=vec(b,3,amp);m=max(abs(p),abs(q));l=[];err=[];d=g['nx']*g['ny']
    for k in range(g['n']):
        i=k%(g['nx']+1);j=k//(g['nx']+1);t=prod(a,d)+prod(p,i*g['ny'])+prod(q,j*g['nx']);v=a if m==0 else summ([a,0 if i==0 else p,0 if j==0 else q]) if i in (0,g['nx']) and j in (0,g['ny']) else summ(t)/d;l.append(v);err.append(0. if m==0 else abs(summ(prod(v,d)+[-u for u in t]))/d/m)
    return l,norm(err)
def factor_solve(f,b):
    n=len(b);y=[]
    for i in range(n):y.append(summ([b[f['permutation'][i]]]+[p for j,v in enumerate(f['L'][i][:i]) for p in prod(-v,y[j])]))
    x=[0.]*n
    for i in range(n-1,-1,-1):x[i]=summ([y[i]]+[p for j in range(i+1,n) for p in prod(-f['U'][i][j],x[j])])/f['U'][i][i]
    return x
def row_norm(A):return max(summ(map(abs,r)) for r in A)
def condition(A,f):
    n=len(A);cols=[factor_solve(f,[float(i==j) for i in range(n)]) for j in range(n)]
    return row_norm([[v/f['scale'] for v in r] for r in A])*row_norm(list(zip(*cols)))
def source_work(g,u):
    return g['area']*summ(p for ids in g['triangles'] for i in ids for j in ids for z in prod(g['source'][i],u[j]) for p in prod(2 if i==j else 1,z))/12
def stiffness_energy(g,u,tensor):
    a,b,c=map(float,tensor);t=[]
    for el in g['local']:
        ds=[two(u[i],-u[el['nodes'][0]]) for i in el['nodes']]
        x,y=[summ(p for i,d in enumerate(ds) for v in d for p in prod(v,el['gradients'][i][j])) for j in range(2)]
        for m,p,q in [(a,x,x),(2*b,x,y),(c,y,y)]:
            for z in prod(p,q):t.extend(prod(m,z))
    return .5*g['area']*summ(t)
def failure(reason):return dict(resolved=False,reason=reason)
def fem2d_solve(nx,ny,Lx,Ly,tensor,source,boundary=(0,0,0),orientation=0):
    g=fem2d_assemble(nx,ny,Lx,Ly,tensor,source,orientation);K=g['K'];free=g['free'];load=g['load'];l,av=affine(g,boundary)
    if av>1e-6:return failure('affine variation under resolution')
    A=[[K[i][j] for j in free] for i in free];rhs=[load[i] for i in free];s=norm(rhs) or 1.
    try:sol=solve_pivoted_lu(A,[v/s for v in rhs])
    except ValueError:return failure('LU unresolved')
    ce=condition(A,sol['factor']);ci=64*len(free)*EPS*ce
    if not ci<=1e-3:return failure('conditioning unresolved')
    correction=[0.]*g['n']
    for i,v in zip(free,sol['coefficients']):correction[i]=v*s
    values=[summ([v,w]) for v,w in zip(l,correction)];cn=norm(correction)
    cv=0. if cn==0 else norm([summ([v,-w,-c]) for v,w,c in zip(values,l,correction)])/cn
    if cv>1e-6:return failure('correction under resolution')
    residual=[summ([v,-w]) for v,w in zip(action(K,values),load)];cr=[summ([v,-w]) for v,w in zip(action(K,correction),load)];ri=norm([residual[i] for i in free]);cri=norm([cr[i] for i in free])
    scale=row_norm(K)*norm([summ([v,-values[0]]) for v in values])+norm(load);nr=0. if scale==0 else ri/scale;cs=row_norm(A)*cn+norm(rhs);cresi=0. if cs==0 else cri/cs
    if not(nr<=1e-7 and cresi<=64*len(free)*EPS):return failure('weak residual unresolved')
    elastic=stiffness_energy(g,values,tensor);external=source_work(g,values);variation=stiffness_energy(g,correction,tensor);work=source_work(g,correction)
    return dict(g,resolved=True,values=values,affineLift=l,correction=correction,residual=residual,residualInfinity=ri,normalizedResidual=nr,correctionResidual=cresi,conditionEstimate=ce,conditionIndicator=ci,affineVisibility=av,correctionVisibility=cv,energy=summ([elastic,-external]),elasticEnergy=elastic,externalWork=external,variationEnergy=variation,work=work,energyGapPrediction=variation,parentBackwardError=sol['backwardError'])
