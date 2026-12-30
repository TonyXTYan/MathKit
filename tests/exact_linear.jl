using Test
include("../julia/exact_linear.jl")
using .ExactLinear
vecstr(s)=isempty(s) ? String[] : String.(split(s,","))
rows(s)=isempty(s) ? Vector{Vector{String}}() : vecstr.(split(s,";"))
ints(s)=parse.(Int,vecstr(s))
opt(s)=s=="-" ? nothing : vecstr(s)
@testset "Independent exact rectangular fixtures" begin
    for line in eachline(joinpath(@__DIR__,"linear-algebra/exact-fixtures.txt"))
        a,b,p,k,part,r,e,w,ops=split(line,"|";keepempty=true)
        A=reduce(vcat,permutedims.(ints.(split(a,";"))))
        piv=ints(p)
        @test exact_linear_system(A,ints(b))==(rank=length(piv),pivots=piv,
            free=setdiff(0:size(A,2)-1,piv),operations=rows(ops),reduced=rows(r),left=rows(e),kernel=rows(k),
            particular=opt(part),witness=opt(w))
    end
end
@testset "Map and domain" begin
    @test exact_map2([0 -2;1 0],[2,3])==(image=["-6","2"],determinant="2")
    @test exact_map2([2 4;1 2],[2,3])==(image=["16","8"],determinant="0")
    a=[2 3;1 -1];b=[0 1;1 0];c=[3 2;-1 1]
    bx=exact_map2(b,[2,4]);cx=exact_map2(c,[2,4])
    @test exact_map2(a,parse.(Int,bx.image)).image==cx.image
    @test cx.determinant=="5"
    @test_throws ArgumentError exact_linear_system(zeros(Int,0,0),Int[])
    @test_throws ArgumentError exact_linear_system([1001;;],[0])
    @test_throws ArgumentError exact_linear_system([1.5;;],[0])
    @test_throws ArgumentError exact_linear_system([1;;],[])
end
