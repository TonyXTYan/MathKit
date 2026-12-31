module Radix2FFT
export radix2_fft
const MAX_N=65536
function twiddle(j,m,inverse)
    q=div(8*j+m,2*m);angle=2pi*(j-q*m/4)/m;c=cos(angle);s=sin(angle)
    x,y=q==0 ? (c,s) : q==1 ? (-s,c) : (-c,-s)
    y=inverse ? y : -y
    (iszero(x) ? 0.0 : x,iszero(y) ? 0.0 : y)
end
function radix2_fft(samples,inverse=false)
    inverse isa Bool && (samples isa AbstractVector || samples isa Tuple)||throw(ArgumentError("FFT shape/direction"))
    n=length(samples);limit=inverse ? 2e100 : 1e100
    1<=n<=MAX_N&&ispow2(n)||throw(ArgumentError("FFT length must be a power of two, at most 65536"))
    a=Vector{NTuple{2,Float64}}(undef,n)
    for (i,p) in enumerate(samples)
        (p isa AbstractVector || p isa Tuple)&&length(p)==2||throw(ArgumentError("FFT finite component range"))
        for x in p
            x isa Real && !(x isa Bool) && -limit<=x<=limit||throw(ArgumentError("FFT finite component range"))
        end
        a[i]=(Float64(p[1]),Float64(p[2]))
    end
    j=0
    for i in 1:n-1
        bit=n>>1
        while j&bit!=0
            j=xor(j,bit);bit>>=1
        end
        j=xor(j,bit)
        if i<j
            a[i+1],a[j+1]=a[j+1],a[i+1]
        end
    end
    m=2
    while m<=n
        h=div(m,2);w=[twiddle(j,m,inverse) for j in 0:h-1]
        for start in 0:m:n-1,j in 0:h-1
            i=start+j+1;k=i+h;xr,xi=a[i];yr,yi=a[k];wr,wi=w[j+1];tr=yr*wr-yi*wi;ti=yr*wi+yi*wr
            a[i]=(xr+tr,xi+ti);a[k]=(xr-tr,xi-ti)
        end
        m*=2
    end
    inverse ? a : [(x/n,y/n) for (x,y) in a]
end
end
