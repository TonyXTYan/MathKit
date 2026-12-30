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
function smooth(values,a,initial)
    y=initial; result=Float64[]
    for x in values
        y=(1-a)*y+a*x;push!(result,y)
    end
    result
end
low_pass(samples,alpha,initial=0) = smooth(data(samples),bound(alpha,1e-12,1),bound(initial,-MAX_VALUE,MAX_VALUE))
function high_pass(samples,alpha)
    x=data(samples);x-low_pass(x,alpha)
end
function filter_response(alpha,frequency)
    a=bound(alpha,1e-12,1);angle=2*pi*bound(frequency,-.5,.5);p=1-a
    re=a+2*p*sin(angle/2)^2;im=p*sin(angle);norm=re*re+im*im
    x=a*re/norm;y=-a*im/norm
    (low=(x=x,y=y),high=(x=1-x,y=-y),noiseGain=a/(2-a))
end
quadrature(x,y)=(x=x,y=y,amplitude=hypot(x,y),phase=iszero(x)&&iszero(y) ? 0. : atan(y,x))
function lock_in(samples,frequency,reference_phase,alpha)
    x=data(samples); f=bound(frequency,-.5,.5);phase=bound(reference_phase,-pi,pi);a=bound(alpha,1e-12,1)
    mx=[2*v*cos(2*pi*f*(j-1)+phase) for (j,v) in enumerate(x)]
    my=[-2*v*sin(2*pi*f*(j-1)+phase) for (j,v) in enumerate(x)]
    (mixedX=mx,mixedY=my,filtered=quadrature.(smooth(mx,a,0.),smooth(my,a,0.)),
      coherent=quadrature(sum(mx)/length(x),sum(my)/length(x)))
end
end
