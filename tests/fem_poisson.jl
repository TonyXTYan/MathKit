using Test
include("../julia/fem_poisson.jl")
using .FemPoisson
nums(s)=parse.(Int,split(s,","))
function fields(a)
 t=a.trial
 join.([a.elementStiffness,vcat(a.elementLoads...),a.stiffnessDiagonal,a.stiffnessOffDiagonal,a.loads,a.values,a.slopes,a.weakResidual,[a.energy],[t.energy],[t.gap],[t.variationEnergy],t.weakResidual],",")
end
@testset "Exact FEM independent fixtures" begin
 for line in readlines(joinpath(@__DIR__,"fixtures/fem-poisson.tsv"))
  k,m,f,l,r,t,expected...=split(line,"|")
  @test fields(poisson_fem_1d(nums(m),nums(f),parse(Int,l),parse(Int,r),String(k),nums(t)))==expected
 end
 @test poisson_fem_1d([0,2],[1,0,0],0,0,"flux").values==["0","2"]
 @test poisson_fem_1d([0,1],[0,0,0],0,1).trial===nothing
 @test poisson_fem_1d(UInt8[0,2],Int8[1,0,0],UInt8(0),Int16(0),"flux").values==["0","2"]
 @test poisson_fem_1d(big.([0,2]),big.([1,0,0]),big(0),big(0),"flux").values==["0","2"]
 for args in [([0,0],[0,0,0],0,0),([1,0],[0,0,0],0,0),([0,9],[0,0,0],0,0),([0,1],[9,0,0],0,0),([0,1],[0,0,0],true,0),([0,1],[0,0,0],0,17),([0,1],[0,0,0],0,0,"foo"),([0,1],[0,0,0],0,1,"dirichlet",[0,0]),([0,big(2)^500],[0,0,0],0,0)]
  @test_throws ArgumentError poisson_fem_1d(args...)
 end
end
