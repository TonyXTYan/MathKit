"""Independent exact Fraction finite-volume; SymPy polynomial product/remainder;
100-digit mpmath boundary layer via direct expm1 quotient."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import math,sys
import sympy as sp
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from python.conservative_spectral import burgers_rusanov_step,spectral_product_alias,boundary_layer_profile
mp.mp.dps=100
def csv(a):return ','.join(map(str,a))
def flat(a):return [v for pair in a for v in pair]
def burg_fields(r):
 return [r["maxSpeed"],r["courant"],csv(r["fluxes"]),csv(r["next"]),r["massBefore"],r["massAfter"],r["entropyBefore"],r["entropyAfter"],r["totalVariationBefore"],r["totalVariationAfter"]]
def alias_fields(r):
 return [str(r["band"]),str(r["grid"]),csv(flat(r["full"])),csv(flat(r["retained"])),csv(flat(r["aliased"])),csv(flat(r["difference"])),str(r["collisionCount"]),str(int(r["safePadding"])),str(int(r["aliasFree"]))]
def burg(a,s,p,q):
 u=[F(v,s) for v in a];m=max(map(abs,u));lam=F(p,q)
 flux=[(x*x+y*y)/4-m*(y-x)/2 for x,y in zip(u,u[1:]+u[:1])]
 new=[x-lam*(flux[i]-flux[i-1]) for i,x in enumerate(u)]
 entropy=lambda v:sum(x*x for x in v)/2
 tv=lambda v:sum(abs(x-y) for x,y in zip(v,v[1:]+v[:1]))
 assert sum(new)==sum(u) and min(u)<=min(new)<=max(new)<=max(u)
 assert entropy(new)<=entropy(u) and tv(new)<=tv(u)
 return dict(maxSpeed=str(m),courant=str(lam*m),fluxes=list(map(str,flux)),next=list(map(str,new)),massBefore=str(sum(u)),massAfter=str(sum(new)),
             entropyBefore=str(entropy(u)),entropyAfter=str(entropy(new)),totalVariationBefore=str(tv(u)),totalVariationAfter=str(tv(new)))
def alias(a,b,N):
 K=(len(a)-1)//2;z=sp.Symbol("z")
 def poly(c):return sp.Poly(sum((x+sp.I*y)*z**i for i,(x,y) in enumerate(c)),z,domain=sp.QQ_I)
 prod=poly(a)*poly(b);rem=prod.rem(sp.Poly(z**N-1,z,domain=sp.QQ_I))
 def pair(x):return [int(sp.re(x)),int(sp.im(x))]
 full=[pair(prod.nth(i)) for i in range(4*K+1)]
 retained=full[K:3*K+1]
 aliased=[pair(rem.nth((k+2*K)%N)) for k in range(-K,K+1)]
 diff=[[x-y for x,y in zip(u,v)] for u,v in zip(aliased,retained)]
 collisions=sum(m!=k and (m-k)%N==0 for k in range(-K,K+1) for m in range(-2*K,2*K+1))
 if N>3*K:assert collisions==0 and all(x==0 for x in flat(diff))
 return dict(band=K,grid=N,full=full,retained=retained,aliased=aliased,difference=diff,collisionCount=collisions,safePadding=N>3*K,aliasFree=not any(flat(diff)))
def layer(p,q,n):
 eps=mp.mpf(p)/q;den=mp.expm1(1/eps)
 return [float(mp.expm1(mp.mpf(i)/n/eps)/den) for i in range(n+1)]
def close(v,w):
 return math.isfinite(v) and (abs(v-w)<=3e-12*abs(w) if abs(w)>=2**-1022 else abs(v-w)<=2e-320)
def cases():
 rng=Random(12350)
 B=[([-8,8],1,1,8),([0]*5,1,64,1),([3]*8,2,1,2),([1,-2,3,-4],1,0,1),([512,-512,0,256]*32,64,8,64)]
 for i in range(50):
  s=rng.randrange(1,65);a=[rng.randrange(-8*s,8*s+1) for _ in range(rng.randrange(2,33))]
  q=rng.randrange(1,65);M=max(map(abs,a));p=rng.randrange(0,min(64,q*s//M if M else 64)+1);B.append((a,s,p,q))
 A=[([[1,0]],[[2,-1]],1),([[0,0],[0,0],[1,0]],[[0,0],[0,0],[1,0]],3),([[0,0],[0,0],[1,0]],[[0,0],[0,0],[1,0]],4)]
 for i in range(48):
  K=rng.randrange(0,9);a=[[rng.randrange(-16,17),rng.randrange(-16,17)] for _ in range(2*K+1)];b=[[rng.randrange(-16,17),rng.randrange(-16,17)] for _ in a]
  N=[2*K+1,3*K+1,rng.randrange(2*K+1,65)][i%3];A.append((a,b,N))
 L=[(1,1,2),(1,2,11),(1,16,16),(1,64,8),(1,1024,64),(7,1024,57),(13,101,64),(1023,1024,31),(1,1024,4096),(1,1,4096),(1,127,33),(9,10,5)]
 return B,A,L
def main():
 B,A,L=cases();lines=[]
 for a,s,p,q in B:
  ref=burg(a,s,p,q);actual=burgers_rusanov_step(a,s,p,q);assert actual==ref
  lines.append('|'.join(["B",csv(a),str(s),str(p),str(q),*burg_fields(ref)]))
 for a,b,N in A:
  ref=alias(a,b,N);assert spectral_product_alias(a,b,N)==ref
  lines.append('|'.join(["A",csv(flat(a)),csv(flat(b)),str(N),*alias_fields(ref)]))
 for p,q,n in L:
  expected=layer(p,q,n);actual=boundary_layer_profile(p,q,n)
  fields=[str(F(p,q)),str(F(q-p,q)),str(F(n*p,q)),str(n*p//q)]
  assert [actual["epsilon"],actual["layerStart"],actual["cellsPerLayer"],str(actual["fullCells"])]==fields
  assert all(close(v,w) for v,w in zip(actual["samples"],expected))
  idx=list(range(n+1)) if n<=128 else sorted(set(range(17))|set(range(n-16,n+1))|set(range(0,n+1,32)))
  lines.append('|'.join(["L",str(p),str(q),str(n),*fields,csv(idx),csv(format(expected[i],'.17g') for i in idx)]))
 content='\n'.join(lines)+'\n';path=ROOT/'tests/fixtures/conservative-spectral.txt'
 if sys.argv[1:]==['--write']:path.write_text(content)
 else:assert path.read_text()==content
 print(len(B),"exact Burgers",len(A),"exact modal products",len(L),"analytic layer cases",sum(n+1 for _,_,n in L),"layer sample comparisons")
if __name__=="__main__":main()
