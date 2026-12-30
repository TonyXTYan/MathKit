using Test
include("../julia/number_theory_lattices.jl");using .NumberTheoryLattices
arr(s)=parse.(Int64,split(s,','));pairs(a)=[a[1:2],a[3:4]]
@testset "SymPy exact fixtures" begin
 for l in eachline(joinpath(@__DIR__,"fixtures","number-theory-lattices.txt"))
    p=split(l,'|')
    if p[1]=="cf"
      @test continued_fraction(parse(Int,p[2]),parse(Int,p[3]))==arr.(split(p[4],';'))
    else
      @test reduce_lattice(arr(p[2]),arr(p[3]))==(basis=pairs(arr(p[4])),transform=pairs(arr(p[5])),determinant=parse(Int,p[6]),reciprocalNumerators=pairs(arr(p[7])),reciprocalDenominator=parse(Int,p[8]),steps=parse(Int,p[9]))
    end
 end
end
@testset "bounds and signed floor" begin
 @test continued_fraction(-1,2)==[[-1,-1,1,1,2],[2,-1,2,0,4]]
 @test continued_fraction(UInt8(1),Int8(2))==continued_fraction(1,2)
 @test reduce_lattice((UInt8(1),Int8(0)),(Int8(0),UInt8(1)))==reduce_lattice([1,0],[0,1])
 for (a,b) in [(1,0),(1,-1),(1000001,1),(typemin(Int),1),(typemax(UInt),1),(true,1),(1.1,1)]
    @test_throws ArgumentError continued_fraction(a,b)
 end
 for (a,b) in [([1,2],[2,4]),([10001,0],[0,1]),((typemin(Int),0),(0,1)),((typemax(UInt),0),(0,1)),((true,0),(0,1))]
    @test_throws ArgumentError reduce_lattice(a,b)
 end
 @test reduce_lattice([2,0],[1,2]).steps==0
end
