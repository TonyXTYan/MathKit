using Test
include("../julia/random_matrices.jl")
using .RandomMatrices
arr(s)=parse.(Float64,split(s,','))
@testset "NumPy oracle" begin
    for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
        startswith(basename(f),"random-matrices-") || continue
        for line in eachline(f)
            k,ns,ms,zs,es,vs,m1,m2,cs,b,a,sc=split(line,'|')
            n,m,s=parse(Int,ns),parse(Int,ms),parse(Float64,sc); c=k=="goe" ? n*(n+1)÷2 : k=="gue" ? n*n : n*m
            z=zs=="seed:123456789" ? ensemble_normals(k,n,m,123456789) : zs=="zero" ? zeros(c) : zs=="ones" ? ones(c) : zs=="mod3" ? [i%3-1 for i in 0:c-1] : arr(zs)
            g=ensemble_spectrum(k,n,m,z,arr(es))
            @test maximum(abs,g.values-arr(vs))<=2e-12*s+nextfloat(0.)
            @test abs(g.moment1-parse(Float64,m1))<=2e-12*s+nextfloat(0.)
            @test abs(g.moment2-parse(Float64,m2))<=2e-12*max(s*s,1e-300)
            @test g.counts==arr(cs) && g.below==parse(Int,b) && g.above==parse(Int,a)
            @test all(>=(0),g.spacings)
        end
    end
end
@testset "guards" begin
    @test spectral_histogram([-2,-1,0,1,2],[-1,0,1])==(counts=[1,2],below=1,above=1)
    @test_throws ArgumentError spectral_histogram([2^53],[2^53,2^53+1])
    @test spectral_histogram([2^53+1],[2^53-1,2^53])==(counts=[1],below=0,above=0)
    @test spectral_histogram([-2^53-1],[-2^53,-2^53+1])==(counts=[1],below=0,above=0)
    @test ensemble_normals("gue",UInt8(3),Int8(3),UInt32(42))==ensemble_normals("gue",3,3,42)
    @test_throws ArgumentError ensemble_matrix("goe",typemin(Int),1,[])
    @test_throws ArgumentError ensemble_matrix("goe",typemax(UInt),1,[])
    @test_throws ArgumentError ensemble_matrix("goe",true,1,[0])
    @test_throws ArgumentError ensemble_matrix("goe",1,1,[1e-71])
    @test_throws ArgumentError ensemble_matrix("goe",1,1,[true])
    @test_throws ArgumentError ensemble_matrix("goe",1,1,[Inf])
    @test_throws ArgumentError spectral_histogram([],[0,0])
    @test ensemble_spectrum("wishart",1,1,[1e-70],[-1,1]).moment2>0
end
