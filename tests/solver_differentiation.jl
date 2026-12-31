using Test
include("../julia/solver_differentiation.jl")
using .SolverDifferentiation
nums(s)=parse.(Float64,split(s,","))
flat(A)=reduce(vcat,A)
function check(a,b,ind)
 @test length(a)==length(b)
 for (x,y,e) in zip(a,b,ind);@test abs(x-y)<=max(2e-12abs(y),e);end
end
@testset "Independent exact solve derivatives" begin
for k in 1:3,line in eachline(joinpath(@__DIR__,"solver-differentiation-$k.txt"))
 a=split(line,"|");n=parse(Int,a[1]);M(s)=[nums(s)[(i-1)*n+1:i*n] for i in 1:n]
 r=differentiate_linear_solve(M(a[2]),nums(a[3]),nums(a[4]),M(a[5]),nums(a[6]))
 for (i,p) in ((7,r.primal),(8,r.adjoint),(9,r.tangent),(10,r.adjointTangent));check(p.x,nums(a[i]),fill(p.error,n));end
 check(flat(r.gradientA),nums(a[11]),flat(r.gradientAAbsoluteIndicators));check(flat(r.hessianVectorA),nums(a[12]),flat(r.hessianVectorAAbsoluteIndicators))
 check([r.objective.value,r.directionalObjective.value],parse.(Float64,a[13:14]),[r.objective.absoluteIndicator,r.directionalObjective.absoluteIndicator]);@test abs(r.dualResidual)<=r.dualAbsoluteIndicator+1e-300
end
end
@testset "Guarded solve domains" begin
for a in (([[1,2]],[1],[1],[[1]],[1]),([[0]],[1],[1],[[1]],[1]),([[1,0],[0,1e-8]],[1,1],[1,1],[[0,0],[0,0]],[0,0]),([[2]],[2],[1],[[1]],[1]),([[1]],[true],[1],[[1]],[1]),([[1e-51]],[1],[1],[[1]],[1]))
 @test_throws ArgumentError differentiate_linear_solve(a...)
end
r=differentiate_linear_solve([[1,0],[0,1]],[0,0],[0,0],[[0,0],[0,0]],[0,0]);@test all(iszero,r.tangent.x);@test all(iszero,flat(r.hessianVectorA))
end
