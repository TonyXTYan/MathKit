using Test
include("../julia/analysis_certificates.jl")
using .AnalysisCertificates
csv(v)=join(v,",")
@testset "exact tolerance and projection certificates" begin
    for l in readlines(joinpath(@__DIR__,"analysis-certificates.tsv"))
        k,a,b,want=split(l,'\t';keepempty=true)
        v=parse.(Int,split(a,','))
        if k in ("reciprocal","half-geometric")
            n=sequence_witness(k,v...);@test check_sequence_witness(k,v...,n)
            n>0&&(@test !check_sequence_witness(k,v...,n-1))
            got=string(n)
        elseif k=="delta"
            d=quadratic_delta(v...);@test check_quadratic_delta(v...,d...);got=csv(d)
        elseif k=="pointwise"
            limit,n=pointwise_power_witness(v...);@test check_pointwise_power_witness(v...,n);got=csv((limit,n))
        elseif k=="nonuniform"
            a,b=nonuniform_power_witness(v...);got=csv((a...,b...))
        elseif k=="inner"
            got=string(polynomial_inner_product_scaled(v,parse.(Int,split(b,','))))
        elseif k=="projection"
            p=finite_legendre_projection(v,parse(Int,b))
            @test p.normSquaredScaled==p.projectionNormSquaredScaled+p.residualNormSquaredScaled
            @test p.projectionNormSquaredScaled>=0 && p.residualNormSquaredScaled>=0
            @test all(iszero,p.residualInnerProductsScaled)
            got=join(csv.([p.basisCoefficientsScaled,p.projectedScaled,p.residualScaled,
              [p.normSquaredScaled,p.projectionNormSquaredScaled,p.residualNormSquaredScaled],p.residualInnerProductsScaled]),";")
        else
            error("unknown fixture")
        end
        @test got==want
    end
    @test !check_quadratic_delta(0,2,0,1,4,1,1)
    @test !check_pointwise_power_witness(1,2,1,10,0)
    @test_throws ArgumentError sequence_witness("reciprocal",true,1)
    @test_throws ArgumentError sequence_witness("half-geometric",1,0)
    @test_throws ArgumentError check_sequence_witness("reciprocal",1,2,-1)
    @test_throws ArgumentError quadratic_delta(1,1,1001,1,2)
    @test_throws ArgumentError pointwise_power_witness(2,1,1,2)
    @test_throws ArgumentError nonuniform_power_witness(0)
    @test_throws ArgumentError finite_legendre_projection([],1)
    @test_throws ArgumentError finite_legendre_projection([1.5],1)
    @test_throws ArgumentError finite_legendre_projection([1],6)
end
