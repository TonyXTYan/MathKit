using Test
include("../julia/finite_algebra.jl")
using .FiniteAlgebra
vals(s)=isempty(s) ? Int[] : parse.(Int,split(s,','))
csv(a)=join([x===nothing ? "-" : string(x) for x in a],",")
mat(a)=join(csv.(a),":")
truth(x)=x ? "1" : "0"
function group_args(s)
    n,g=split(s,';';keepempty=true)
    (parse(Int,n),isempty(g) ? Vector{Vector{Int}}() : vals.(split(g,':')))
end
@testset "finite group and modular algebra exact oracle" begin
    for l in readlines(joinpath(@__DIR__,"finite-algebra.tsv"))
        k,a,b,want=split(l,'\t';keepempty=true)
        if k=="group"
            g=finite_permutation_group(group_args(a)...)
            @test check_finite_group_table(g.table,g.identity,g.inverses)
            got=join([mat(g.elements),mat(g.table),csv(g.inverses),mat(g.orbits),mat(g.conjugacyClasses),truth(g.abelian)],"~")
        elseif k=="subgroup"
            h=finite_permutation_subgroup(group_args(a)...,vals(b))
            got=join([truth(h.isSubgroup),truth(h.normal),mat(h.leftCosets),mat(h.rightCosets),h.quotientTable===nothing ? "-" : mat(h.quotientTable)],"~")
        elseif k=="compose"
            got=csv(permutation_compose(vals(a),vals(b)))
        elseif k=="inverse"
            got=csv(permutation_inverse(vals(a)))
        elseif k=="ring"
            r=finite_modular_ring(parse(Int,a))
            got=join([mat(r.add),mat(r.multiply),csv(r.inverses),csv(r.units),truth(r.field)],"~")
        elseif k=="ring-summary"
            r=finite_modular_ring(parse(Int,a));got=join([csv(r.inverses),csv(r.units),truth(r.field)],"~")
            @test all((z!==nothing)==(exact_gcd(i-1,r.modulus)==1) for (i,z) in enumerate(r.inverses))
        elseif k=="mod"
            r=modular_arithmetic(vals(a)...);got=csv((r.a,r.b,r.sum,r.product,r.negative,r.gcd,r.inverse))
        elseif k=="gcd"
            got=string(exact_gcd(vals(a)...))
        else
            error(k)
        end
        @test got==want
    end
    @test_throws ArgumentError permutation_inverse([0,0])
    @test_throws ArgumentError permutation_inverse([false,true])
    @test_throws ArgumentError finite_permutation_group(2,fill([0,1],13))
    @test_throws ArgumentError finite_permutation_subgroup(2,[[1,0]],[0,0])
    @test_throws ArgumentError finite_permutation_subgroup(2,[[1,0]],[2])
    @test_throws ArgumentError modular_arithmetic(1,0,0)
    @test_throws ArgumentError finite_modular_ring(65)
    @test_throws ArgumentError exact_gcd(1000001,0)
    @test_throws ArgumentError check_finite_group_table([[0,1],[1,2]],0,[0,1])
    @test !check_finite_group_table([[0,1,2],[1,0,1],[2,2,0]],0,[0,1,2])
    @test !check_finite_group_table([[0,1],[1,0]],1,[0,1])
end
