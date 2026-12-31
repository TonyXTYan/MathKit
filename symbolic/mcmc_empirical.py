"""Reproducible teaching comparison, not a convergence or IID test."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.mcmc import mh_sample,gibbs_sample,mcmc_diagnostics
import numpy as np
from fractions import Fraction as F

def normalize(w):
    s=sum(w);return [F(v,s) for v in w]
def report(label,states,p):
    v=np.asarray(states[1024:],dtype=int)
    freq=np.bincount(v,minlength=len(p))/len(v)
    d=mcmc_diagnostics(list(map(int,v)),0,128)
    print(f"{label}: n={len(v)}, TV={sum(abs(float(x)-y) for x,y in zip(p,freq))/2:.8f}, empirical ESS={d['ess']:.3f}, frequencies={np.round(freq,6).tolist()}")
w=[1,3,7,2]
q=[[2,5,1,0],[1,1,8,1],[2,4,0,1],[1,0,5,2]]
p=normalize(w);Q=list(map(normalize,q))
k=[[min(Q[i][j],p[j]*Q[j][i]/p[i]) if i!=j else F(0) for j in range(4)] for i in range(4)]
for i in range(4):k[i][i]=1-sum(k[i])
assert all(sum(row)==1 for row in k) and all(sum(p[i]*k[i][j] for i in range(4))==p[j] for j in range(4))
rng=np.random.Generator(np.random.PCG64(15469));s=[0]
for _ in range(8192):s.append(int(rng.choice(4,p=list(map(float,k[s[-1]])))))
report("independent NumPy ideal MH",s,p)
r=mh_sample(w,q,0,15469,8192);report("MathKit deterministic midpoint LCG MH",r["states"],p)
joint=[[1,3],[2,6]];p=normalize([1,3,2,6]);s=[0]
for _ in range(8192):
    x,y=divmod(s[-1],2)
    if rng.integers(2)==0:x=int(rng.choice(2,p=list(map(float,normalize([joint[i][y] for i in range(2)])))))
    else:y=int(rng.choice(2,p=list(map(float,normalize(joint[x])))))
    s.append(2*x+y)
report("independent NumPy ideal Gibbs",s,p)
r=gibbs_sample(joint,0,15469,8192);report("MathKit deterministic midpoint LCG Gibbs",r["states"],p)
print("NumPy",np.__version__,"; one finite teaching example each; not an assertion of IID, convergence or calibrated ESS.")
