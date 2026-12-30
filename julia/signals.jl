"""Bounded real sampled spectra, windows and lock-in. See docs/signal-processing.md."""
module Signals
include("fourier.jl")
using .Fourier: fourier_coefficients
export window_weights, real_spectrum, alias_frequency, low_pass, high_pass, filter_response, lock_in
const MAX_SAMPLES=2048
const MAX_VALUE=1e100
function bound(x,lo,hi)
    x isa Real && !(x isa Bool) && lo<=x<=hi && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected bounded finite real"))
    Float64(x)
end
function count(n)
    n isa Integer && !(n isa Bool) && 1<=n<=MAX_SAMPLES ||
        throw(ArgumentError("Expected 1–2048 samples"))
    Int(n)
end
function data(x)
    x isa AbstractVector || throw(ArgumentError("Expected real samples"))
    count(length(x)); bound.(x,-MAX_VALUE,MAX_VALUE)
end
function window_weights(n,kind="rectangular")
    n=count(n)
    kind in ("rectangular","hann")||throw(ArgumentError("Unknown window"))
    [kind=="rectangular"||n==1 ? 1. : sin(pi*j/n)^2 for j in 0:n-1]
end
function real_spectrum(samples,sample_rate,kind="rectangular",fft_length=length(samples))
    values=data(samples);fs=bound(sample_rate,1e-100,1e100);n=length(values);l=count(fft_length)
    l>=n||throw(ArgumentError("FFT length must not truncate samples"))
    w=window_weights(n,kind);total=sum(w)
    padded=[(j<=n ? values[j]*w[j] : 0.,0.) for j in 1:l]
    bins=map(fourier_coefficients(padded)[1:l÷2+1]) do (k,x,y)
        factor=k==0||(iseven(l)&&k==l÷2) ? 1. : 2.
        (frequency=k/l*fs,x=x,y=y,amplitude=factor*hypot(x,y)*l/total,power=factor*(x*x+y*y)*l/n)
    end
    (coherentGain=total/n,meanSquare=sum(p->p[1]^2,padded)/n,bins=bins)
end
function alias_frequency(frequency,sample_rate)
    fs=bound(sample_rate,1e-100,1e100)
    f=rem(bound(frequency,-2.0^30*fs,2.0^30*fs),fs)
    f<=-fs/2 ? f+=fs : f>fs/2 ? f-=fs : nothing
    iszero(f) ? 0. : f
end
function compensated_sum(values)
    s=c=0.
    for v in values
        t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t
    end
    s+c
end
function turn_pair(turns,residual=0.)
    r=rem(turns,1);q=round(Int,4*r);quadrant=mod(q,4)
    # Remove the rounded quarter before adding the product residual.
    delta=(r-q/4)+residual
    delta==0 && return ((1.,0.),(0.,1.),(-1.,0.),(0.,-1.))[quadrant+1]
    angle=2*pi*delta;c,s=cos(angle),sin(angle)
    ((c,s),(-s,c),(-c,-s),(s,-c))[quadrant+1]
end
function sample_pair(f,j)
    product=f*j
    turn_pair(rem(product,1),fma(f,Float64(j),-product))
end
function reference_pair(phase)
    phase==0 && return (1.,0.)
    abs(phase)==Float64(pi) && return (-1.,0.)
    phase==Float64(pi)/2 && return (0.,1.)
    phase==-Float64(pi)/2 && return (0.,-1.)
    cos(phase),sin(phase)
end
function conditioning(v,w,d)
    scale=abs(v)+abs(w);scale==0 ? 1. : abs(d)/scale
end
function smooth(values,a,initial)
    y=initial; result=Float64[]
    for x in values
        y=(1-a)*y+a*x;push!(result,y)
    end
    result
end
low_pass(samples,alpha,initial=0) = smooth(data(samples),bound(alpha,1e-12,1),bound(initial,-MAX_VALUE,MAX_VALUE))
function high_pass(samples,alpha)
    values=data(samples);a=bound(alpha,1e-12,1);p=1-a
    low=high=previous=0.;result=Float64[]
    for x in values
        delta=x-previous;direct=x-low;recursive=high+delta
        high=p*(conditioning(x,low,direct)>=conditioning(high,delta,recursive) ? direct : recursive)
        low=p*low+a*x;previous=x;push!(result,high)
    end
    result
end
function filter_response(alpha,frequency)
    a=bound(alpha,1e-12,1);f=bound(frequency,-.5,.5);p=1-a
    sh=sin(pi*f);u=(2*p*sh)*sh;v=p*turn_pair(f)[2];re=a+u
    t=v/re;norm=1+t*t;ar=a/re;ur=(2*p*sh/re)*sh
    x=ar/norm;y=-ar*t/norm
    (low=(x=x,y=y),high=(x=(ur+t*t)/norm,y=ar*t/norm),noiseGain=a/(2-a))
end
quadrature(x,y)=(x=x,y=y,amplitude=hypot(x,y),phase=iszero(x)&&iszero(y) ? 0. : atan(y,x))
function lock_in(samples,frequency,reference_phase,alpha)
    x=data(samples); f=bound(frequency,-.5,.5);phase=bound(reference_phase,-pi,pi);a=bound(alpha,1e-12,1)
    cr,sr=reference_pair(phase);mx=Float64[];my=Float64[]
    for (j,v) in enumerate(x)
        c,s=sample_pair(f,j-1);push!(mx,2*v*(c*cr-s*sr));push!(my,-2*v*(s*cr+c*sr))
    end
    (mixedX=mx,mixedY=my,filtered=quadrature.(smooth(mx,a,0.),smooth(my,a,0.)),
      coherent=quadrature(compensated_sum(mx)/length(x),compensated_sum(my)/length(x)))
end
end
