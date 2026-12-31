using Test
include("../julia/constant_curvature_geodesics.jl")
using .ConstantCurvatureGeodesics
vals(s)=parse.(Float64,split(s,','))
@testset "Independent high-precision embeddings" begin
 for row in eachline(joinpath(@__DIR__,"fixtures/constant-curvature-geodesics.tsv"))
    f=split(row,'|');a=vals(f[2]);expected=vals(f[3]);v=(f[1]=="s" ? sphere_geodesic : hyperbolic_geodesic)(a...)
    actual=collect(Iterators.flatten((v.startPosition,v.startTangent,v.startTransport,v.position,v.tangent,v.transverse,v.transport)))
    for (x,y) in zip(actual,expected)
        @test abs(x-y)<=1e-12max(1,abs(y))
        @test abs(x-y)<=v.errorIndicator
    end
    @test v.maxResidual<=1e-8
    @test v.signedDistance==a[1]*a[5]
    for (x,flags) in ((v.position,v.positionRelativeResolved),(v.tangent,v.tangentRelativeResolved),(v.transport,v.transportRelativeResolved))
        @test flags==map(q->abs(q)>1024v.errorIndicator,x)
    end
 end
 @test sphere_geodesic(1,0,0,0,Float64(pi)/2,0).position==(0.,0.,1.)
 @test hyperbolic_geodesic(1,2,0,0,-2,0).position==(1.,0.,0.)
 @test_throws ArgumentError sphere_geodesic(1e-50,0,0,0,3e-274,0)
 @test_throws ArgumentError sphere_geodesic(1e-50,0,0,0,-3e-274,0)
 @test sphere_geodesic(1,0,0,0,floatmin(Float64),0).signedDistance==floatmin(Float64)
 @test_throws ArgumentError sphere_geodesic(1,0,0,0,prevfloat(floatmin(Float64)),0)
 @test_throws ArgumentError sphere_geodesic(1,typemax(UInt128),0,0,0,0)
 @test_throws ArgumentError sphere_geodesic(1,typemin(Int128),0,0,0,0)
 @test_throws ArgumentError sphere_geodesic(true,0,0,0,0,0)
 @test_throws ArgumentError hyperbolic_geodesic(1,4,0,0,2,0)
 @test sphere_geodesic(UInt8(1),Int8(0),0,0,0,0).position==(1.,0.,0.)
end
