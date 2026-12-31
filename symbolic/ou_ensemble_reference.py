"""Independent Gaussian strong/weak terminal formula and empirical coupled comparison.
No convergence theorem or proof of independence of the finite seeded teaching stream.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import mpmath as mp
from python.ou_sde import ou_ensemble
mp.mp.dps=100
x0=2.;theta=3.;k=1.;sigma=.5;n=64;dt=1/n;T=n*dt;blocks=[1,2,4,8,16];seed=153;reps=128
def coefficients(H):
    h=mp.mpf(k)*H;a=mp.exp(-h);c=-mp.expm1(-h)/h;v=-mp.expm1(-2*h)/(2*h);s=mp.sqrt(v-c*c)
    return a,c,s,v
def theory(block):
    H=mp.mpf(dt)*block;m=n//block;a,c,s,v=coefficients(H);q=1-k*H
    bias=(q**m-a**m)*(mp.mpf(x0)-theta)
    # Coupled same Wiener integral: Var(error) sums independent interval noises;
    # c is shared coefficient, s the orthogonal conditional residual.
    var=sigma**2*H*mp.fsum((q**j-a**j*c)**2+(a**j*s)**2 for j in range(m))
    return float(mp.sqrt(bias*bias+var)),float(bias)
# Independent NumPy PCG64 standard normals and coupled integral; large enough
# for a useful comparison, no reuse of the product RNG/affine implementation.
rng=np.random.default_rng(821731);R=8192
z=rng.standard_normal((R,n));b=rng.standard_normal((R,n));a,c,s,v=map(float,coefficients(mp.mpf(dt)))
d=np.sqrt(dt)*z;i=np.sqrt(dt)*(c*z+s*b)
exact=np.full(R,x0)
for j in range(n):exact=a*exact+(1-a)*theta+sigma*i[:,j]
m=float(theta+mp.exp(-k*T)*(x0-theta));V=float(mp.mpf(sigma)**2*(-mp.expm1(-2*k*T))/(2*k))
assert abs(exact.mean()-m)<6*np.sqrt(V/R)
assert abs(np.var(exact,ddof=1)-V)<6*V*np.sqrt(2/(R-1))
reference=ou_ensemble(x0,k,theta,sigma,dt,seed,n,blocks,reps)
assert reference["count"]==reps
print("Gaussian analytic marginal",m,V,"independent NumPy",float(exact.mean()),float(np.var(exact,ddof=1)))
print("Teaching finite pseudo-stream exact marginal",reference["sampleMean"],reference["sampleVariance"],"seed",reference["seed"])
print("block dt analytic_RMSE analytic_bias NumPy_RMSE NumPy_bias seeded_RMSE seeded_bias seeded_weakSE seeded_rmseSE")
for level in reference["levels"]:
    block=level["block"];H=dt*block;em=np.full(R,x0);dw=d.reshape(R,n//block,block).sum(axis=2)
    for j in range(n//block):em=em+k*H*(theta-em)+sigma*dw[:,j]
    err=em-exact;q=err*err;rmse=float(np.sqrt(q.mean()));bias=float(err.mean());se=float(err.std(ddof=1)/np.sqrt(R));rse=float(q.std(ddof=1)/np.sqrt(R)/(2*rmse))
    tr,tb=theory(block);assert abs(rmse-tr)<6*rse;assert abs(bias-tb)<6*se
    print(block,H,tr,tb,rmse,bias,level["strongRmse"],level["meanError"],level["weakSe"],level["rmseSe"])
print("No inference that LCG samples are independent or exact Gaussian; weak and strong quantities are paired, not fitted universal orders.")
