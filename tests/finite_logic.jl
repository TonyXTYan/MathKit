using Test
include("../julia/finite_logic.jl")
using .FiniteLogic
@testset "bounded controlled English golden fixtures" begin
    for l in readlines(joinpath(@__DIR__,"logic-fixtures.tsv"))
        f=split(l,'\t')
        if f[1]=="invalid"
            @test_throws ArgumentError analyse_finite_statement(f[2])
        else
            a=analyse_finite_statement(f[2])
            @test a.certificate.truth==(f[1]=="true")
            @test a.notation==f[3]
            @test a.lean==f[4]
            @test analyse_finite_statement(a.english).ast==a.ast
            @test check_finite_certificate(f[2],a.certificate)
        end
    end
    s="there exists x in {1,2}: x equals 2"
    a=analyse_finite_statement(s)
    @test !check_finite_certificate(s,merge(a.certificate,(truth=false,)))
    @test !check_finite_certificate(s,merge(a.certificate,(truth=1,)))
    @test_throws ArgumentError analyse_finite_statement(repeat(" ",2049)*"1 equals 1")
    @test_throws ArgumentError analyse_finite_statement("1 equals 1\u00a0")
end
function signature(c)
    t=Int(c.truth)
    hasproperty(c,:operands)&&return "A$t:"*join(c.operands,",")
    hasproperty(c,:cases)&&return "Q$t:"*c.variable*"["*join([string(z.value)*":"*signature(z.proof) for z in c.cases],",")*"]"
    "C$t["*join(signature.(c.children),",")*"]"
end
@testset "SymPy exact certificate oracle" begin
    for l in readlines(joinpath(@__DIR__,"logic-oracle.tsv"))
        t,s,sig=split(l,'\t')
        c=analyse_finite_statement(s).certificate
        @test c.truth==(t=="true")
        @test signature(c)==sig
    end
end
