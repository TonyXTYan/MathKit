using Test
include("../julia/orthogonal_polynomials.jl")
using .OrthogonalPolynomials
@testset "Orthogonal polynomial modes" begin
    for row in eachline(joinpath(@__DIR__,"special-functions/orthogonal-fixtures.tsv"))
        f,ns,xs,cs,rest...=split(row,'\t')
        n,x=parse(Int,ns),parse(Float64,xs)
        v,d,d2,t0,t1,t2,norm,mode,mt=parse.(Float64,rest)
        @test orthogonal_coefficients(f,n)==parse.(Int,split(cs,','))
        for (a,b,t) in zip(orthogonal_jet(f,n,x),(v,d,d2),(t0,t1,t2))
            @test abs(a-b)<=t
        end
        @test abs(orthogonal_norm_squared(f,n)-norm)<=2e-15*norm
        @test abs(orthogonal_mode(f,n,x)-mode)<=mt
    end
    for f in ("hermite","laguerre")
        for n in (-1,13,1.5,NaN,true,"1")
            @test_throws ArgumentError orthogonal_jet(f,n,1)
        end
        for x in (Inf,NaN,true,"1",33,-9)
            @test_throws ArgumentError orthogonal_jet(f,2,x)
        end
    end
    @test_throws ArgumentError orthogonal_jet("laguerre",2,-nextfloat(0.0))
    @test_throws ArgumentError orthogonal_coefficients("unknown",2)
end

@testset "Validated integer order representations" begin
    for f in ("hermite","laguerre"), k in (0,1,2,12), T in (UInt,UInt8,Int8,Int16,BigInt)
        n=T(k)
        @test orthogonal_coefficients(f,n)==orthogonal_coefficients(f,k)
        @test orthogonal_jet(f,n,0.75)==orthogonal_jet(f,k,0.75)
        @test orthogonal_norm_squared(f,n)==orthogonal_norm_squared(f,k)
        @test orthogonal_mode(f,n,0.75)==orthogonal_mode(f,k,0.75)
    end
    for f in ("hermite","laguerre"), n in (UInt(13),typemax(UInt),Int8(-1),big(2)^128,-big(2)^128)
        @test_throws ArgumentError orthogonal_coefficients(f,n)
        @test_throws ArgumentError orthogonal_jet(f,n,0.75)
        @test_throws ArgumentError orthogonal_norm_squared(f,n)
        @test_throws ArgumentError orthogonal_mode(f,n,0.75)
    end
end
