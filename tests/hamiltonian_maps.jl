using Test
include("../julia/hamiltonian_maps.jl")
using .HamiltonianMaps
include("../julia/symplectic.jl")
using .Symplectic
ints(s)=s=="-" ? Int64[] : parse.(Int64,split(s,","))
rows(s,n)=[collect(x) for x in Iterators.partition(ints(s),n)]
@testset "Exact Hamiltonian fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","hamiltonian-maps.txt"));@test length(lines)==210
 for line in lines
    a=split(line,"|");typ=a[1]
    if typ=="B"
        @test planar_poisson_bracket(rows(a[2],3),rows(a[3],3))==rows(a[4],3)
    elseif typ=="R"
        @test_throws ArgumentError canonical_shear_orbit(ints(a[2])...)
    elseif typ=="S"
        r=canonical_shear_orbit(ints(a[2])...);@test r.rows==rows(a[3],8)
        @test a[4]=="-" ? r.finiteTimeLogStretch===nothing : abs(r.finiteTimeLogStretch-parse(Float64,a[4]))<1e-12
    elseif typ=="H"
        r=harmonic_step_certificate(ints(a[2])...);@test r.verlet==rows(a[3],6);@test r.euler==rows(a[4],6)
        q,p,n=ints(a[2]);for i in 1:n
            next=velocity_verlet_step(identity,x->[-x[1]],[q],[p],0.5);q=next.q[1];p=next.p[1];row=r.verlet[i+1]
            @test (q,p)==(row[1]/row[3],row[2]/row[3])
        end
    else
        error("unknown fixture")
    end
 end
end
@testset "Guards" begin
 for t in [(1,0,0,9),(5,0,0,1),(0,0,3,1),(true,0,1,1),(0,0,0,1.5),(1,1,2,8),(typemin(Int64),0,0,0),(typemax(UInt64),0,0,0),(0,0,typemin(Int8),0)]
    @test_throws ArgumentError canonical_shear_orbit(t...)
 end
 @test canonical_shear_orbit(UInt8(0),Int8(0),Int8(0),UInt8(8)).rows[end]==[0,0,1,8,0,1,66,1]
 @test harmonic_step_certificate(Int8(-4),UInt8(4),UInt8(4))==harmonic_step_certificate(-4,4,4)
 @test_throws ArgumentError harmonic_step_certificate(0,0,5)
 @test_throws ArgumentError harmonic_step_certificate(0,0,typemax(UInt64))
 @test_throws ArgumentError planar_poisson_bracket([[typemin(Int64),0,1]],[])
 @test_throws ArgumentError planar_poisson_bracket([[3,2,1]],[])
 @test_throws ArgumentError planar_poisson_bracket([(1,1,true)],[])
 @test_throws ArgumentError planar_poisson_bracket(fill([0,0,1],16),[])
 @test planar_poisson_bracket([[1,0,1],[1,0,-1]],[[0,1,1]])==[]
end
