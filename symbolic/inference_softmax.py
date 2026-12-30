"""Independent high precision likelihood and NumPy classifier oracle.
Digit patterns are original deterministic seven-segment glyphs, not a
handwriting dataset; train/held-out pixels are disjoint."""
from pathlib import Path
import sys,math,re
import numpy as np
import sympy as s
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=90
def fmt(x):return '-' if x is None else format(float(x),'.17g')
def csv(xs):return ','.join(fmt(x) for x in xs)
def mat(xs):return ':'.join(csv(x) for x in xs)
def m(x):return mp.mpf(float(x))
def symbolic_checks():
    x,mu,sigma,k,lam=s.symbols('x mu sigma k lam',real=True)
    ll=-(x-mu)**2/(2*sigma**2)-s.log(sigma)-s.log(2*s.pi)/2
    assert s.simplify(s.diff(ll,mu)-(x-mu)/sigma**2)==0
    assert s.simplify(-s.diff(ll,mu,2)-1/sigma**2)==0
    p=k*s.log(lam)-lam-s.log(s.factorial(k))
    assert s.simplify(s.diff(p,lam)-(k/lam-1))==0
    z=s.symbols('z:3',real=True);Z=sum(s.exp(i) for i in z)
    loss=s.log(Z)-z[1]
    for j in range(3):assert s.simplify(s.diff(loss,z[j])-(s.exp(z[j])/Z-int(j==1)))==0
def reference_soft(z,label):
    z=list(map(m,z));mx=max(z);ex=[mp.exp(x-mx) for x in z];den=sum(ex);ld=mp.log(den)
    p=[x/den for x in ex];lp=[x-mx-ld for x in z]
    return p,lp,z.index(mx),-lp[label],[v-int(i==label) for i,v in enumerate(p)],mx,ld
def np_batch(W,B,X,Y):
    W=np.asarray(W,dtype=np.float64);B=np.asarray(B,dtype=np.float64);X=np.asarray(X,dtype=np.float64);Y=np.asarray(Y,dtype=np.int64)
    Z=X@W.T+B;shift=Z-Z.max(axis=1,keepdims=True);E=np.exp(shift);P=E/E.sum(axis=1,keepdims=True)
    lp=shift-np.log(E.sum(axis=1,keepdims=True));loss=-lp[np.arange(len(Y)),Y].mean()
    pred=np.argmax(Z,axis=1);D=P.copy();D[np.arange(len(Y)),Y]-=1
    G=D.T@X/len(Y);bg=D.mean(axis=0);eta=1/np.mean(1+np.sum(X*X,axis=1))
    return loss,float(np.mean(pred==Y)),G,bg,eta,pred
def build_inference():
    symbolic_checks();rows=[]
    def row(k,args,out):rows.append('\t'.join([k,args,out]))
    for xs,mu,sig in [([1,2,3],2,1),([-2,0,3],0,2),([1e6,-1e6,0],1e6,1e-6),
                      ([999999.99,999999.98,999999.97],999999.98,1e-3),([0],0,1e6),
                      ([.1,.2,.3,.4],.25,.1),([0,0,0],1,1)]:
        Y=list(map(m,xs));n=len(Y);M=m(mu);S=m(sig);est=sum(Y)/n
        ll=-n*(mp.log(S)+mp.log(2*mp.pi)/2)-sum((x-M)**2 for x in Y)/(2*S*S)
        out=[n,est,ll,sum(x-M for x in Y)/(S*S),n/(S*S),S/mp.sqrt(n)]
        row('gauss',csv(xs)+';'+csv([mu,sig]),csv(out))
        ll=-n*(mp.log(S)+mp.log(2*mp.pi)/2)-sum((x-est)**2 for x in Y)/(2*S*S)
        se=S/mp.sqrt(n);z=mp.sqrt(2)*mp.erfinv(mp.mpf('.95'))
        row('gaussfit',csv(xs)+';'+csv([sig]),csv([n,est,ll,0,n/(S*S),se,est-z*se,est+z*se]))
    for xs,lam in [([0,0],0),([0,1],0),([1,2,3],2),([0],1e-6),([4096,4095,4096],4096),([4096,0,1],1e6),
                   ([1]*16,.25),([0,0,1],1/3),([0,0],3),([4000,4001,4002],4001)]:
        def po(mu):
            n=len(xs);S=sum(xs);est=mp.mpf(S)/n
            if mu==0:return [n,S,est,0 if S==0 else None,None,None,None], 'zero-boundary' if S==0 else 'impossible-at-zero'
            L=sum(k*mp.log(mu)-mu-mp.loggamma(k+1) for k in xs)
            return [n,S,est,L,S/mu-n,n/mu,mp.sqrt(mu/n)],'interior'
        r,status=po(m(lam));row('poisson',csv(xs)+';'+csv([lam]),csv(r)+';'+status)
        r,status=po(mp.mpf(sum(xs))/len(xs));row('poissonfit',csv(xs),csv(r)+';'+status)
    for z,y in [([0,0],0),([1,2,3],0),([-4,0,4],1),([1e12,1e12-1,1e12-2],1),
                ([-1e12,1e12,0],0),([1000,-1000],1),([0,-700,-745,-1000],3),([1e12]*16,15),
                ([-5,-5,-4,-4],3),([1,-1],0)]:
        p,lp,pred,loss,g,mx,ld=reference_soft(z,y)
        row('soft',csv(z)+';'+str(y),';'.join([csv(p),csv(lp),csv([pred,loss,mx,ld]),csv(g)]))
    for W,B,X,act in [([[1,-2,3],[-1,2,-3]],[.5,-.5],[1,2,3],'linear'),
                      ([[1,1],[-1,-1],[0,0]],[0,0,1],[3,2],'relu'),
                      ([[1000,1000]],[-1000],[1e6,1e6],'linear')]:
        pre=np.asarray(W)@np.asarray(X)+np.asarray(B);v=np.maximum(0,pre) if act=='relu' else pre
        row('dense',';'.join([mat(W),csv(B),csv(X),act]),';'.join([csv(pre),csv(v)]))
    batches=[([[.1,-.2],[.3,.4]],[-.1,.2],[[1,2],[-1,0],[0,1]],[0,1,0]),
             ([[0,0,0]]*3,[0]*3,[[0,0,0],[1,0,1]],[2,1]),
             ([[1000,0],[-1000,0]],[0,0],[[1000,0],[-1000,0]],[1,0]),
             ([[.2],[.2],[.2]],[0,0,0],[[2],[2]],[0,0])]
    for W,B,X,Y in batches:
        W=np.asarray(W,dtype=float);B=np.asarray(B,dtype=float);loss,acc,G,bg,safe,pred=np_batch(W,B,X,Y)
        eta=.5*safe
        if np.max(np.abs(W-eta*G))<=1000 and np.max(np.abs(B-eta*bg))<=1000:
            row('batch',';'.join([mat(W),csv(B),mat(X),csv(Y),fmt(eta)]),
                ';'.join([csv([loss,acc,safe]),mat(G),csv(bg),mat(W-eta*G),csv(B-eta*bg)]))
        if np.max(np.abs(W))<1:
            eps=1e-6
            for i,j in np.ndindex(W.shape):
                d=np.zeros_like(W);d[i,j]=eps
                q=(np_batch(W+d,B,X,Y)[0]-np_batch(W-d,B,X,Y)[0])/(2*eps)
                assert abs(q-G[i,j])<1e-8
            for i in range(len(B)):
                d=np.zeros_like(B);d[i]=eps
                q=(np_batch(W,B+d,X,Y)[0]-np_batch(W,B-d,X,Y)[0])/(2*eps)
                assert abs(q-bg[i])<1e-8
    return '\n'.join(rows)+'\n',len(rows)
def digits():
    seg={'a':[(0,x) for x in range(1,4)],'b':[(y,4) for y in (1,2)],'c':[(y,4) for y in (4,5)],
         'd':[(6,x) for x in range(1,4)],'e':[(y,0) for y in (4,5)],'f':[(y,0) for y in (1,2)],
         'g':[(3,x) for x in range(1,4)]}
    codes=['abcdef','bc','abdeg','abcdg','bcfg','acdfg','acdefg','abc','abcdefg','abcdfg']
    clean=[]
    for code in codes:
        v=[0]*35
        for c in code:
            for y,x in seg[c]:v[5*y+x]=1
        clean.append(tuple(v))
    assert len(set(clean))==10
    train=[(i,x) for i,x in enumerate(clean)];used=set(clean);held=[]
    for d,x in enumerate(clean):
        c=0
        for j in range(35):
            idx=(7*d+3*j)%35;v=list(x);v[idx]^=1;v=tuple(v)
            if v in used:continue
            train.append((d,v));used.add(v);c+=1
            if c==3:break
        assert c==3
    for d,x in enumerate(clean):
        c=0
        for j in range(35):
            idx=(7*d+3*j)%35;v=list(x);v[idx]^=1;v=tuple(v)
            if v in used:continue
            held.append((d,v));used.add(v);c+=1
            if c==4:break
        assert c==4
    assert set(x for _,x in train).isdisjoint(x for _,x in held)
    X=np.array([x for _,x in train],dtype=float);Y=[y for y,_ in train]
    H=np.array([x for _,x in held],dtype=float);HY=[y for y,_ in held]
    W=np.zeros((10,35));B=np.zeros(10);eta=.9*np_batch(W,B,X,Y)[4];steps=180
    losses=[]
    for i in range(steps):
        loss,acc,G,bg,safe,_=np_batch(W,B,X,Y)
        if i in [0,59,119,179]:losses.append(loss)
        W-=eta*G;B-=eta*bg
    loss,acc,G,bg,safe,pred=np_batch(W,B,X,Y);hl,ha,*_,hp=np_batch(W,B,H,HY)
    losses.append(loss)
    meta='\n'.join([csv([steps,eta,acc,ha,loss,hl]),csv(losses),mat(W),csv(B),csv(pred),csv(hp)])+'\n'
    data='\n'.join(f'{split}\t{y}\t{csv(x)}' for split,records in [('train',train),('heldout',held)] for y,x in records)+'\n'
    return data,meta,acc,ha
def seed_coverage():
    # Independent NumPy statistical check, not a production random stream.
    rng=np.random.default_rng(20261230)
    N=24;mu=1.25;sigma=2.;rep=20000
    arr=rng.normal(mu,sigma,(rep,N)).mean(axis=1);se=sigma/math.sqrt(N)
    coverage=np.mean(np.abs(arr-mu)<=1.959963984540054*se)
    assert abs(coverage-.95)<.01 and abs(arr.mean()-mu)<4*se/math.sqrt(rep)
    assert abs(arr.std(ddof=1)/se-1)<.03
    print(f'independent NumPy seeded Gaussian coverage {coverage:.5f} ({rep} trials), SE ratio {arr.std(ddof=1)/se:.5f}')
def compare_reference_text(expected,actual):
    # NumPy matmul/summation may differ by a few ulps with another BLAS.
    # Preserve exact field delimiters/order and nonnumerical labels,
    # tolerate only small numerical differences.
    a=re.split(r'([\t\n;:,])',expected);b=re.split(r'([\t\n;:,])',actual)
    assert len(a)==len(b)
    for x,y in zip(a,b):
        if x==y:continue
        try:u,v=float(x),float(y)
        except ValueError:raise AssertionError((x,y))
        assert math.isclose(u,v,rel_tol=2e-10,abs_tol=2e-10),(x,y)

if __name__=='__main__':
    text,n=build_inference();data,meta,acc,ha=digits()
    items=[('inference-softmax.tsv',text),('synthetic-digits.tsv',data),('synthetic-digits-reference.txt',meta)]
    for p,v in items:
        path=ROOT/'tests'/p
        if sys.argv[1:]==['--write-fixtures']:path.write_text(v)
        elif p=='synthetic-digits.tsv':assert path.read_text()==v
        else:compare_reference_text(path.read_text(),v)
    print(n,'independent high-precision inference/softmax and NumPy cases')
    print(f'seven-segment synthetic train/heldout accuracy: {acc:.3f}/{ha:.3f}; 40 train, 40 heldout, 180 steps')
    seed_coverage()

# Cancellation references are evaluated from exact stored binary floats (not decimal idealisations).
# The strict tests in each implementation use these values rather than an absolute 2e-10 floor.
def cancellation_references():
    from fractions import Fraction as F
    from itertools import permutations
    mp.mp.dps=450
    samples=[1e6,1e-12,-1e6]
    for order in permutations(samples):
        acc=sum(map(F,order))
        assert float(acc/3)==float(F(1e-12)/3)
        assert abs(float(acc/(F(1e-6)**2))-1)<3e-16
    a,b=F(1+2**-27),F(1-2**-27)
    assert a*b-1==-F(1,2**54)
    assert float(sum(map(F,[1000.,1e-13,-1000.]))*F(-1,6))==-1.6666666666666667e-14
    lam=F(1/3);assert float((1-3*lam)/lam)==1.6653345369377348e-16
    for gap in (40,100,700):
        t=mp.exp(-gap);loss=mp.log1p(t);grad=-t/(1+t)
        assert loss>0 and grad<0
        print('strict saturation reference',gap,float(loss),float(grad))
if __name__=='__main__':cancellation_references()
