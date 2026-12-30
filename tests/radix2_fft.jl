using Test
include("../julia/radix2_fft.jl")
using .Radix2FFT
include("../julia/fourier.jl")
using .Fourier
pairs(s)=[(x[1],x[2]) for x in Iterators.partition(parse.(Float64,split(s,",")),2)]
err(a,b,scale)=maximum(abs(x-y)/scale for (p,q) in zip(a,b) for (x,y) in zip(p,q))
@testset "100 digit fixtures and original DFT" begin
 count=0
 for f in 1:4,line in readlines(joinpath(@__DIR__,"fixtures","radix2-fft-$f.txt"))
    a=split(line,"|");inv=a[1]=="1";x=pairs(a[2]);expected=pairs(a[3]);original=copy(x)
    scale=maximum(abs(v) for p in x for v in p)*(inv ? length(x) : 1);scale=iszero(scale) ? 1.0 : scale
    y=radix2_fft(x,inv);@test err(y,expected,scale)<2e-12;@test x==original
    if !inv
        main=[(p[2],p[3]) for p in fourier_coefficients(x)];@test err(y,main,scale)<2e-12
    end
    count+=1
 end
 @test count==84
end
@testset "Guards and actual roundtrip" begin
 a=[(1,0),(0,1),(-1,0),(0,-1)];f=radix2_fft(a);@test f==[(0,0),(1,0),(0,0),(0,0)];@test radix2_fft(f,true)==a
 t=nextfloat(0.0);@test radix2_fft([(t,0),(t,0)])[1][1]==t
 for a in [[],[(1,0),(2,0),(3,0)],[(NaN,0)],[(Inf,0)],[(1e101,0)],[(1,)],[(true,0)],[(1,0),nothing],fill((0,0),65537),[(big(10)^1000,0)]]
    @test_throws ArgumentError radix2_fft(a)
 end
 @test_throws ArgumentError radix2_fft([(1,0)],1)
 @test_throws ArgumentError radix2_fft([(3e100,0)],true)
 @test radix2_fft([(2e100,0)],true)==[(2e100,0)]
 @test radix2_fft([(typemin(Int64),UInt8(1))])==[(Float64(typemin(Int64)),1.0)]
 for n in [1024,8192,65536]
    a=[(sin(i*0.317),cos(i*0.193)) for i in 0:n-1]
    @test err(radix2_fft(radix2_fft(a),true),a,1.0)<2e-12
 end
end
