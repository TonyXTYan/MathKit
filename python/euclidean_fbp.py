"""Bounded Euclidean disk sinograms and parallel-beam FFT ramp reference."""
import math
from .radix2_fft import radix2_fft
PI=math.pi
EPS=2**-52
def _integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _real(x,a,b):
    if type(x) not in (int,float) or not a<=x<=b:raise ValueError("bounded finite real")
    return float(x)
def _count(n):
    n=_integer(n,8,256)
    if n&(n-1):raise ValueError("detector power of two")
    return n
def _sample(x):
    x=_real(x,-1e60,1e60)
    if x and abs(x)<1e-100:raise ValueError("sample under-resolution")
    return x
def _sum(xs):
    s=c=0.
    for v in xs:
        t=s+v;c+=(s-t)+v if abs(s)>=abs(v) else (v-t)+s;s=t
    return s+c
def _geom(n,m,h,span):
    n=_count(n);m=_integer(m,2,128);h=_real(h,1e-3,1e3);span=_real(span,PI/16,PI)
    spacing=2*h/n;step=span/m;detectors=[(j-(n-1)/2)*spacing for j in range(n)];angles=[(j+.5)*step for j in range(m)]
    cosines=[0. if span==PI and 2*j+1==m else math.cos(a) for j,a in enumerate(angles)]
    sines=[1. if span==PI and 2*j+1==m else math.sin(a) for j,a in enumerate(angles)]
    return n,m,h,span,spacing,step,detectors,angles,cosines,sines
def _disks(ds,h):
    if not isinstance(ds,(tuple,list)) or len(ds)>16:raise ValueError("at most 16 disks")
    out=[]
    for q in ds:
        if not isinstance(q,(tuple,list)) or len(q)!=4:raise ValueError("disk [cx,cy,radius,amplitude]")
        x,y,r,a=_real(q[0],-h,h),_real(q[1],-h,h),_real(q[2],h/1024,h),_real(q[3],-1e50,1e50)
        if math.hypot(x,y)+r>.8*h:raise ValueError("disk outside bounded field")
        if a and abs(a)<1e-50:raise ValueError("disk amplitude under-resolution")
        out.append((x,y,r,a))
    return out
def disk_parallel_sinogram(disks,detectors,angles,half_range,angle_span=PI):
    n,m,h,span,spacing,step,ts,angs,cs,ss=_geom(detectors,angles,half_range,angle_span);ds=_disks(disks,h);near=0;projections=[]
    for c,s in zip(cs,ss):
        row=[]
        for t in ts:
            terms=[]
            for x,y,r,a in ds:
                d=abs(_sum([t,-x*c,-y*s]));gap=r-d
                if abs(gap)<=64*EPS*h:near+=1
                terms.append(0. if gap<=0 else 2*a*math.sqrt(gap*(r+d)))
            row.append(_sample(_sum(terms)))
        projections.append(row)
    return dict(projections=projections,detectors=ts,angles=angs,detectorSpacing=spacing,angleStep=step,angleSpan=span,fullAngle=span==PI,nearTangentCount=near)
def _filter_args(h,filter,padding):
    h=_real(h,1e-3,1e3)
    if filter not in ('ramp','hann') or type(padding) is not int or padding not in (2,4):raise ValueError("ramp/hann and padding 2/4")
    return h
def ramp_filtered_projection(row,half_range,filter="ramp",padding=2):
    if not isinstance(row,(tuple,list)):raise ValueError("projection row")
    n=_count(len(row));h=_filter_args(half_range,filter,padding);r=[_sample(x) for x in row];p=n*padding;spacing=2*h/n;max_frequency=1/(2*spacing)
    padded=[[r[i] if i<n else 0.,0.] for i in range(p)];spectrum=radix2_fft(padded)
    weights=[]
    for k in range(p):
        b=min(k,p-k);ramp=b/(p*spacing);weights.append(ramp*(0. if b==p//2 else .5*(1+math.cos(2*PI*b/p))) if filter=='hann' else ramp)
    inverse=radix2_fft([[v[0]*w,v[1]*w] for v,w in zip(spectrum,weights)],True)
    filtered=[v[0] for v in inverse[:n]];max_imag=max(abs(v[1]) for v in inverse);max_sample=max(map(abs,r));indicator=128*EPS*(1+math.log2(p))*max_sample*max_frequency*math.sqrt(p)
    if not math.isfinite(max_imag) or max_imag>indicator or not all(map(math.isfinite,filtered)):raise ValueError("filter residue unresolved")
    return dict(filtered=filtered,fftLength=p,detectorSpacing=spacing,maxFrequency=max_frequency,frequencyWeights=weights,maxImaginary=max_imag,roundoffIndicator=indicator)
def _interp(r,u):
    n=len(r)
    if u<0 or u>n-1:raise ValueError("pixel outside sampled detector interval")
    if u==n-1:return r[-1]
    j=math.floor(u);f=u-j;return (1-f)*r[j]+f*r[j+1]
def parallel_filtered_backprojection(projections,half_range,image_size,image_half_extent,angle_span=PI,filter="ramp",padding=2):
    if not isinstance(projections,(tuple,list)) or not projections or not isinstance(projections[0],(tuple,list)):raise ValueError("sinogram shape")
    d,m,h,span,spacing,step,ts,angs,cs,ss=_geom(len(projections[0]),len(projections),half_range,angle_span)
    n=_integer(image_size,8,128);extent=_real(image_half_extent,h/1024,h)
    if extent*(1-1/n)*math.sqrt(2)>ts[-1]*(1-64*EPS):raise ValueError("image grid outside sampled field")
    rs=[]
    for row in projections:
        if not isinstance(row,(tuple,list)) or len(row)!=d:raise ValueError("rectangular sinogram")
        rs.append(ramp_filtered_projection(row,h,filter,padding))
    grid=[(j-(n-1)/2)*(2*extent/n) for j in range(n)]
    image=[[step*_sum(_interp(r['filtered'],_sum([x*c,y*s])/spacing+(d-1)/2) for r,c,s in zip(rs,cs,ss)) for x in grid] for y in grid]
    indicator=step*_sum(r['roundoffIndicator']+128*EPS*d*max(map(abs,r['filtered'])) for r in rs);max_imag=max(r['maxImaginary'] for r in rs)
    if not math.isfinite(indicator) or any(not math.isfinite(v) for row in image for v in row):raise ValueError("reconstruction unresolved")
    return dict(image=image,grid=grid,filteredProjections=[r['filtered'] for r in rs],detectors=ts,angles=angs,angleSpan=span,angleStep=step,fullAngle=span==PI,detectorSpacing=spacing,fftLength=rs[0]['fftLength'],filter=filter,padding=padding,maxImaginary=max_imag,roundoffIndicator=indicator,relativeResolved=[[abs(v)>1024*indicator for v in row] for row in image])
