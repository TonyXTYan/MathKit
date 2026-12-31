using Test
include("../julia/exact_qp.jl")
using .ExactQP
v(s)=String.(split(s,","))
ints(s)=parse.(Int,v(s))
mat(s)=reduce(vcat,permutedims.(ints.(split(s,";"))))
@testset "61 independent exact QP certificates" begin
for k in 1:2
    for line in eachline(joinpath(@__DIR__,"numerical-analysis/exact-qp-fixtures-"*string(k)*".txt"))
        f=split(line,"|");kind=f[1];A=mat(f[2]);b=ints(f[3]);r=kind=="b" ? box_quadratic_program(A,b,ints(f[4]),ints(f[5])) : simplex_quadratic_program(A,b,parse(Int,f[4]))
        @test r.status==f[6]
        @test r.convexityMargin==parse(Int,f[7])
        @test r.certificateValid
        if r.status=="infeasible"
            if kind=="b";@test r.index==parse(Int,f[19]);end
            continue
        end
        @test r.x==v(f[8])
        @test r.gradient==v(f[9])
        @test r.activeState==v(f[12])
        @test r.objective==f[13]
        @test r.quadraticEnergy==f[14]
        @test r.linearEnergy==f[15]
        @test r.patternsChecked==parse(Int,f[16])
        @test r.systemsSolved==parse(Int,f[17])
        if kind=="b"
            @test r.lowerMultipliers==v(f[10])
            @test r.upperMultipliers==v(f[11])
            @test r.searchPattern==v(f[18])
            @test box_quadratic_certificate(A,b,ints(f[4]),ints(f[5]),r.x).certificateValid
        else
            @test r.lambda==f[10]
            @test r.nonnegativeMultipliers==v(f[11])
            @test r.searchSupport==(f[18]=="_" ? Int[] : ints(f[18]))
            @test simplex_quadratic_certificate(A,b,parse(Int,f[4]),r.x,r.lambda).certificateValid
        end
    end
end
end
@testset "Rational capacities and typed guards" begin
A=[1 0;0 1];b=[0,0]
@test simplex_quadratic_program(UInt8[1 0;0 1],Int8[0,-1],UInt8(2)).certificateValid
@test simplex_quadratic_certificate(A,b,1,["1/2","1/2"],"-1/2").certificateValid
for x in [["-1","2"],["1","1"],["0","1"]]
    @test !simplex_quadratic_certificate(A,b,1,x).certificateValid
end
@test !box_quadratic_certificate(A,b,[1,0],[0,1],["0","0"]).certificateValid
for x in [["2/4","1/2"],["-0","1"],["65","0"],["1/999999937","1/999999929"]]
    @test_throws ArgumentError simplex_quadratic_certificate(A,b,1,x)
end
@test_throws ArgumentError simplex_quadratic_certificate(A,b,1,["1/2","1/2"],"10001")
@test_throws ArgumentError simplex_quadratic_certificate(A,b,1,["1/999999937","0"],"1/999999929")
for q in Any[[0;;],[17;;],[true;;],[1.5;;],[typemin(Int);;],[typemax(UInt);;],[1 1;1 1],[2 1;0 2]]
    @test_throws ArgumentError simplex_quadratic_program(q,zeros(Int,size(q,1)),1)
end
end
