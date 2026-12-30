"""Iterative binary64 radix-2 FFT, normalized forward and unscaled inverse."""
import math
MAX_N=65536
def twiddle(j,m,inverse):
    q=(8*j+m)//(2*m);angle=math.tau*(j-q*m/4)/m;c,s=math.cos(angle),math.sin(angle)
    x,y=(c,s) if q==0 else (-s,c) if q==1 else (-c,-s)
    return x or 0.0,(y if inverse else -y) or 0.0
def radix2_fft(samples,inverse=False):
    if type(inverse) is not bool or not isinstance(samples,(list,tuple)):raise ValueError("FFT shape/direction")
    n=len(samples);limit=2e100 if inverse else 1e100
    if n<1 or n>MAX_N or n&(n-1):raise ValueError("FFT length must be a power of two, at most 65536")
    a=[]
    for p in samples:
        if not isinstance(p,(list,tuple)) or len(p)!=2 or any(type(x) not in (int,float) or not -limit<=x<=limit for x in p):raise ValueError("FFT finite component range")
        a.append([float(p[0]),float(p[1])])
    j=0
    for i in range(1,n):
        bit=n>>1
        while j&bit:j^=bit;bit>>=1
        j^=bit
        if i<j:a[i],a[j]=a[j],a[i]
    m=2
    while m<=n:
        h=m//2;w=[twiddle(j,m,inverse) for j in range(h)]
        for start in range(0,n,m):
            for j in range(h):
                i=start+j;k=i+h;xr,xi=a[i];yr,yi=a[k];wr,wi=w[j];tr=yr*wr-yi*wi;ti=yr*wi+yi*wr
                a[i]=[xr+tr,xi+ti];a[k]=[xr-tr,xi-ti]
        m*=2
    if not inverse:
        for p in a:p[0]/=n;p[1]/=n
    return a
