module TimeFrequency
include("radix2_fft.jl")
include("fourier.jl")
using .Radix2FFT: radix2_fft
using .Fourier: fourier_coefficients
export stft,inverse_stft,frame_window,linear_convolution,circular_convolution
const LIMIT=1e100;const MIN=1e-150;const MAX_N=16384;const MAX_FRAME=2048;const MAX_FFT=4096;const MAX_CELLS=262144
integer(v,lo,hi)=v isa Integer&&!(v isa Bool)&&lo<=v<=hi
bounded(v,lim=LIMIT,minimum=MIN)=v isa Union{Integer,AbstractFloat}&&!(v isa Bool)&&-lim<=v<=lim&&isfinite(Float64(v))&&(v==0||abs(Float64(v))>=minimum)
function real_input(x,cap=MAX_N)
    x isa Union{AbstractVector,Tuple}&&1<=length(x)<=cap&&all(bounded,x)||throw(ArgumentError("bad real samples"));Float64[v for v in x]
end
function ksum(values)
    a=c=0.
    for v in values
        t=a+v;c+=abs(a)>=abs(v) ? (a-t)+v : (v-t)+a;a=t
    end
    a+c
end
function transform(a,inverse=false)
    ispow2(length(a)) && return radix2_fft(a,inverse)
    n=length(a);t=fourier_coefficients([(x,inverse ? -y : y) for (x,y) in a])
    [inverse ? (x*n,-y*n) : (x,y) for (_,x,y) in t]
end
function real_transform(a)
    n=length(a);f=transform([(v,0.) for v in a]);f[1]=(ksum(a)/n,0.)
    if iseven(n);f[n÷2+1]=(ksum(isodd(j) ? v : -v for (j,v) in enumerate(a))/n,0.);end
    for k in 1:(n-1)÷2
        r=(f[k+1][1]+f[n-k+1][1])/2;i=(f[k+1][2]-f[n-k+1][2])/2
        f[k+1]=(r,i);f[n-k+1]=(r,-i)
    end
    f
end
function frame_window(n,kind="hann")
    integer(n,1,MAX_FRAME)&&kind in ("rectangular","hann","hamming")||throw(ArgumentError("bad frame window"));n=Int(n)
    [kind=="rectangular"||n==1 ? 1. : kind=="hann" ? sin(pi*j/n)^2 : .08+.92*sin(pi*j/n)^2 for j in 0:n-1]
end
function plan(n,L,hop,F,fs,kind,boundary,center)
    integer(n,1,MAX_N)&&integer(L,1,MAX_FRAME)&&integer(hop,1,MAX_FFT)&&integer(F,L,MAX_FFT)&&(ispow2(Int(F))||F<=256)&&
      fs isa Union{Integer,AbstractFloat}&&!(fs isa Bool)&&1e-12<=fs<=1e12&&boundary in ("zero","valid")&&center isa Bool&&!(boundary=="valid"&&center)||throw(ArgumentError("bad STFT plan"))
    n,L,hop,F=Int.((n,L,hop,F));fs=Float64(fs);w=frame_window(L,kind);first=center ? -(L÷2) : 0
    last=boundary=="valid" ? fld(n-L,hop) : center ? cld(n-1,hop) : fld(n-1,hop)
    last>=0&&(last+1)*F<=MAX_CELLS||throw(ArgumentError("empty or oversized STFT plan"))
    starts=[first+i*hop for i in 0:last]
    (;starts,times=[(s+(L-1)/2)/fs for s in starts],windowWeights=w,windowPower=ksum(v*v for v in w),frequencyHz=[k*fs/F for k in 0:F÷2],backend=ispow2(F) ? "radix2" : "direct")
end
function stft(samples,L,hop,F=L,fs=1.,kind="hann",boundary="zero",center=true)
    x=real_input(samples);p=plan(length(x),L,hop,F,fs,kind,boundary,center);L,hop,F=Int.((L,hop,F));fs=Float64(fs);w=p.windowWeights
    frames=[real_transform([j<L&&0<=s+j<length(x) ? x[s+j+1]*w[j+1] : 0. for j in 0:F-1]) for s in p.starts]
    amplitude=[[hypot(r,i)*sqrt((k==0||iseven(F)&&k==F÷2 ? 1 : 2)*F/p.windowPower) for (k,(r,i)) in zip(0:F÷2,f[1:F÷2+1])] for f in frames]
    power=[r.^2 for r in amplitude];density=[(r.*sqrt(F/fs)).^2 for r in amplitude]
    (;p...,frames,power,density,signalLength=length(x),frameLength=L,hop,fftLength=F,sampleRate=fs,kind,boundary,center,binWidthHz=fs/F)
end
function check_frame(f,F)
    f isa Union{AbstractVector,Tuple}&&length(f)==F&&all(v->v isa Union{AbstractVector,Tuple}&&length(v)==2&&all(x->bounded(x,2e100,0.),v),f)||throw(ArgumentError("bad inverse frame"))
    a=[(Float64(v[1]),Float64(v[2])) for v in f]
    for k in 0:F-1
        r=a[mod(-k,F)+1];a[k+1][1]==r[1]&&a[k+1][2]==-r[2]||throw(ArgumentError("non-Hermitian inverse frame"))
    end
    a
end
function inverse_stft(frames,n,L,hop,F=L,fs=1.,kind="hann",boundary="zero",center=true)
    p=plan(n,L,hop,F,fs,kind,boundary,center);n,L,hop,F=Int.((n,L,hop,F));w=p.windowWeights
    frames isa Union{AbstractVector,Tuple}&&length(frames)==length(p.starts)||throw(ArgumentError("inverse frame count"))
    num=zeros(n);cor=zeros(n);coverage=zeros(n)
    for (start,f) in zip(p.starts,frames)
        y=transform(check_frame(f,F),true);sc=maximum(abs,Iterators.flatten(y));sc=sc==0 ? 1. : sc
        any(v->abs(v[2])>1e-10*sc,y)&&throw(ArgumentError("nonreal inverse frame"))
        for j in 0:L-1
            k=start+j;0<=k<n||continue;k+=1
            v=w[j+1]*y[j+1][1];t=num[k]+v;cor[k]+=abs(num[k])>=abs(v) ? (num[k]-t)+v : (v-t)+num[k];num[k]=t;coverage[k]+=w[j+1]^2
        end
    end
    mincov,maxcov=extrema(coverage);mincov>1e-12*maxcov||throw(ArgumentError("unresolved overlap-add coverage"))
    samples=(num.+cor)./coverage;all(isfinite,samples)||throw(ArgumentError("nonfinite synthesis"))
    (;samples,coverage,minCoverage=mincov,maxCoverage=maxcov,backend=p.backend)
end
function convolution(a,b,circular)
    a=real_input(a,4096);b=real_input(b,4096);circular&&length(a)!=length(b)&&throw(ArgumentError("circular length mismatch"))
    n=circular ? length(a) : length(a)+length(b)-1;F=circular ? n : nextpow(2,n)
    (ispow2(F)||F<=256)||throw(ArgumentError("unsupported circular length"))
    sa=maximum(abs,a);sb=maximum(abs,b);sa=sa==0 ? 1. : sa;sb=sb==0 ? 1. : sb
    x=real_transform([j<=length(a) ? a[j]/sa : 0. for j in 1:F]);y=real_transform([j<=length(b) ? b[j]/sb : 0. for j in 1:F])
    z=transform([(F*(r*u-i*v),F*(r*v+i*u)) for ((r,i),(u,v)) in zip(x,y)],true)
    scale=sa*sb;samples=[r*scale for (r,i) in z[1:n]];all(isfinite,samples)||throw(ArgumentError("nonfinite convolution"))
    direct=length(a)*length(b)<=65536;corrections=0;reference_residual=direct ? 0. : nothing
    if direct
        for k in 0:n-1
            lo=circular ? 0 : max(0,k-length(b)+1);hi=circular ? length(a)-1 : min(k,length(a)-1)
            r=ksum(a[i+1]*b[(circular ? mod(k-i,n) : k-i)+1] for i in lo:hi)
            d=abs(samples[k+1]-r);reference_residual=max(reference_residual,d/scale)
            if d>5e-10*max(abs(samples[k+1]),abs(r));samples[k+1]=r;corrections+=1;end
        end
    end
    (;samples,fftLength=F,backend=ispow2(F) ? "radix2" : "direct",directReference=direct,corrections,referenceResidual=reference_residual)
end
linear_convolution(a,b)=convolution(a,b,false)
circular_convolution(a,b)=convolution(a,b,true)
end
