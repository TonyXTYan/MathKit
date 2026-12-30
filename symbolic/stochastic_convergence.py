"""Empirical coupled error study with supplied quantized normal increments.
This is not the production RNG or a general convergence theorem."""
import sys
from pathlib import Path
from fractions import Fraction
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.stochastic_reference import paired_gbm_dyadic,dyadic_importance_estimate
rng=np.random.default_rng(686900)
n=256;N=512;dt=4;blocks=[1,2,4,8,16]
# The fine supplied grid is dyadic tick-quantized; its increments are not exact Gaussian.
D=np.rint(rng.normal(0,np.sqrt(dt/1024),(N,n))*1024).astype(np.int64)
errors=np.empty((len(blocks),N,2))
for j,row in enumerate(D):
    d=row.tolist()
    for i,b in enumerate(blocks):
        g=paired_gbm_dyadic(1024,128,512,dt,d,b)
        errors[i,j,:]=[g["coarse"]["euler"][-1]-g["exactFinal"],g["coarse"]["milstein"][-1]-g["exactFinal"]]
rmse=np.sqrt(np.mean(errors**2,axis=1))
bias=np.mean(errors,axis=1);se=np.std(errors,axis=1,ddof=1)/np.sqrt(N)
slopes=np.polyfit(np.log(np.array(blocks)*dt/1024),np.log(rmse),1)[0]
print("dt, Euler RMSE, Milstein RMSE, Euler signed bias ± SE, Milstein signed bias ± SE")
for i,b in enumerate(blocks):print(f"{b*dt/1024:.8f} {rmse[i,0]:.8g} {rmse[i,1]:.8g} {bias[i,0]:+.7g} ± {se[i,0]:.7g} {bias[i,1]:+.7g} ± {se[i,1]:.7g}")
print("log-log empirical slopes",slopes)
assert np.all(rmse[1:]>rmse[:-1]) and np.all(rmse[:,1]<rmse[:,0])
# Analytic two-state importance example: proposal q=(1/2,1/2), target p=(3/4,1/4), f=(1,4).
p=[Fraction(3,4),Fraction(1,4)];q=[Fraction(1,2)]*2;f=[1,4]
truth=sum(a*b for a,b in zip(p,f));z=[a*b/c for a,b,c in zip(p,f,q)]
var=sum(a*(b-truth)**2 for a,b in zip(q,z))
direct=sum(a*(b-truth)**2 for a,b in zip(p,f))
g=dyadic_importance_estimate([1024,4096],[1536,512])
assert Fraction(*g["ordinary"])==truth and Fraction(*g["effectiveSize"])==Fraction(8,5)
print(f"exact two-state importance mean {truth}; proposal one-draw variance {var}; direct target variance {direct}")
