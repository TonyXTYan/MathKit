"""Exact finite torus Radon and adjoint; continuous disk chord reference."""
import math
def _int(x,lo,hi):return type(x) is int and lo<=x<=hi
def _prime(p):return type(p) is int and p in (2,3,5,7)
def _vec(a,n,cap):return isinstance(a,(tuple,list)) and len(a)==n and all(_int(x,-cap,cap) for x in a)
def _dirs(p,d):
    if not _prime(p) or not isinstance(d,(tuple,list)) or not 1<=len(d)<=p+1 or not all(_int(x,0,p) for x in d) or len(set(d))!=len(d):raise ValueError('bad finite Radon directions')
def _bin(p,d,x,y):return x if d==p else (y-d*x)%p
def radon_forward(p,image,directions):
    _dirs(p,directions)
    if not _vec(image,p*p,10000):raise ValueError('bad finite image')
    out=[]
    for d in directions:
        row=[0]*p
        for i,v in enumerate(image):row[_bin(p,d,i%p,i//p)]+=v
        out.append(row)
    return out
def radon_adjoint(p,rays,directions):
    _dirs(p,directions)
    if not isinstance(rays,(tuple,list)) or len(rays)!=len(directions) or not all(_vec(r,p,1000000) for r in rays):raise ValueError('bad finite projections')
    return [sum(rays[j][_bin(p,d,i%p,i//p)] for j,d in enumerate(directions)) for i in range(p*p)]
def radon_slice(p,image,direction,k):
    _dirs(p,[direction])
    if not _int(k,0,p-1):raise ValueError('bad slice frequency')
    projection=radon_forward(p,image,[direction])[0];freq=[k,0] if direction==p else [(-k*direction)%p,k]
    pb=[0]*p;ib=[0]*p
    for b,v in enumerate(projection):pb[(k*b)%p]+=v
    for i,v in enumerate(image):ib[(freq[0]*(i%p)+freq[1]*(i//p))%p]+=v
    return dict(frequency=freq,projectionBuckets=pb,imageBuckets=ib)
def radon_reconstruct(p,rays,ridge=0):
    if not _prime(p) or not _int(ridge,0,100):raise ValueError('bad finite reconstruction')
    back=radon_adjoint(p,rays,list(range(p+1)));a=p+ridge;n=p*p;total=sum(back);den=a*(a+n)
    nums=[(a+n)*v-total for v in back];totalN=sum(nums)
    return dict(numerators=nums,denominator=den,normalResidual=[a*v+totalN-den*b for v,b in zip(nums,back)],backprojection=back)
def radon_disk(radius,offset,scale):
    if not _int(radius,1,10000) or not _int(offset,-10000,10000) or not _int(scale,1,10000):raise ValueError('bad uniform disk')
    s=abs(offset);product=0 if s>=radius else (radius-s)*(radius+s)
    return dict(chordSquared=[4*product,scale*scale],chord=2*math.sqrt(product)/scale)
