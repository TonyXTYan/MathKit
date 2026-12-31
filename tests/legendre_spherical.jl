using Test
include("../julia/legendre_spherical.jl")
using .LegendreSpherical
nums(s)=parse.(Float64,split(s,","))
close(a,b,t=2e-11)=abs(a-b)<=t*max(1,abs(b))
relative(a,b,t=2e-11)=b==0 ? close(a,b,2e-13) : abs(a-b)<=max(2nextfloat(0.),t*abs(b))
vecclose(a,b)=length(a)==length(b)&&all(close(x,y) for (x,y) in zip(a,b))
@testset "785 independent exact/high precision fixtures" begin
for k in 1:4
    for line in eachline(joinpath(@__DIR__,"special-functions/legendre-spherical-fixtures-"*string(k)*".txt"))
        f=split(line,"|");l=parse(Int,f[2])
        if f[1]=="c"
            r=legendre_coefficients(l);@test r.numerators==split(f[3],",");@test r.denominator==f[4]
        elseif f[1]=="j"
            r=legendre_jet(l,parse(Float64,f[3]));@test vecclose([r.value,r.derivative,r.secondDerivative],nums(f[4]))
        elseif f[1]=="a"
            r=associated_legendre(l,parse(Int,f[3]),parse(Float64,f[4]));a=nums(f[5]);@test relative(r.value,a[1]);@test relative(r.polarDerivative,a[2])
        elseif f[1]=="s"
            r=spherical_harmonic(l,parse(Int,f[3]),parse(Float64,f[4]),parse(Float64,f[5]))
            @test vecclose(r.value,nums(f[6]));@test vecclose(r.thetaDerivative,nums(f[7]));@test vecclose(r.phiDerivative,nums(f[8]))
            @test relative(r.amplitude,parse(Float64,f[9]));@test relative(r.normalization,parse(Float64,f[10]))
            @test f[11]=="null" ? r.absSquared===nothing : relative(r.absSquared,parse(Float64,f[11]),4e-11)
            @test f[12]=="null" ? r.logAbsSquared===nothing : close(r.logAbsSquared,parse(Float64,f[12]),1e-11)
        else
            r=gauss_legendre(l);@test vecclose(r.nodes,nums(f[3]));@test vecclose(r.weights,nums(f[4]));@test r.certificateValid;@test r.theoreticalDegree==2l-1
        end
    end
end
end
@testset "Ordinary and spherical normalization by Gauss rule" begin
r=gauss_legendre(16)
for l in 0:15
    for k in 0:15
        v=sum(w*legendre_jet(l,x).value*legendre_jet(k,x).value for (x,w) in zip(r.nodes,r.weights))
        @test close(v,l==k ? 2/(2l+1) : 0.,2e-13)
    end
    for m in -l:l
        v=2pi*sum(w*spherical_harmonic(l,m,acos(x),0).absSquared for (x,w) in zip(r.nodes,r.weights))
        @test close(v,1.,2e-13)
    end
end
end
@testset "Typed and pole guards" begin
@test legendre_coefficients(UInt8(16))==legendre_coefficients(16)
@test associated_legendre(UInt8(2),Int8(-1),0.4)==associated_legendre(2,-1,0.4)
for l in Any[-1,17,1.5,true,typemax(UInt),typemin(Int)]
    @test_throws ArgumentError legendre_jet(l,0)
end
for x in Any[nextfloat(1.),prevfloat(-1.),NaN,true]
    @test_throws ArgumentError legendre_jet(2,x)
end
@test_throws ArgumentError associated_legendre(2,typemin(Int),0.)
@test_throws ArgumentError spherical_harmonic(2,1,2.0^-61,0.)
@test_throws ArgumentError spherical_harmonic(2,1,big"1e-400",0.)
@test_throws ArgumentError gauss_legendre(0)
r=spherical_harmonic(16,16,2.0^-59,0.)
@test r.amplitude!=0&&r.absSquared===nothing&&isfinite(r.logAbsSquared)
end
