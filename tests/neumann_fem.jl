using Test
include("../julia/NeumannFem.jl")
using .NeumannFem
csv(a)=join(a,",")
rows(a)=join(csv.(a),";")
maybe(x)=x===nothing ? "-" : x
function enc(q)
    a=[rows(q.elementLoads),csv(q.stiffnessDiagonal),csv(q.stiffnessOffDiagonal),csv(q.sourceLoads),csv(q.boundaryLoads),csv(q.loads),q.sourceIntegral,maybe(q.compatibilityResidual),string(Int(q.constantNullspace)),string(Int(q.compatible))]
    s=q.solution
    s===nothing&&return join([a;"-"],"|")
    append!(a,[csv(s.values),csv(s.slopes),csv(s.weakResidual),s.mean,s.strainEnergy,s.work,s.energy,rows(s.referenceCells),csv(s.referenceDerivatives),s.referenceMean,maybe(s.meanZeroReferenceShift),s.derivativeErrorSquared,s.referenceEnergyPrediction])
    t=s.trial
    append!(a,t===nothing ? ["-"] : [t.energy,t.energyGap,t.variationEnergy,t.mean,csv(t.weakResidual)])
    join(a,"|")
end
@testset "exact Neumann FEM" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/neumann-fem.tsv"))
        mode,l,r,f,t,e=split(line,'\t');q=neumann_fem1d(parse.(Int,split(f,',')),mode,parse(Int,l),parse(Int,r),t=="-" ? nothing : parse.(Int,split(t,',')))
        @test enc(q)==e
    end
    x=neumann_fem1d([0,0],"NN",0,0,[1000,1000]);@test x.solution.trial.energyGap=="0";@test x.solution.mean=="0"
    @test neumann_fem1d([1,1],"NN",0,0).solution===nothing
    for args in (([],"NN",0,0),((1,true),"NN",0,0),([1,1001],"NN",0,0),([1,1],"DD",0,0),([1,1],"DN",0,0,[1,2]),([1,1],"ND",0,0,[0,1]),((typemin(Int),0),"NN",0,0),((typemax(UInt),0),"NN",0,0))
        @test_throws ArgumentError neumann_fem1d(args...)
    end
    @test enc(neumann_fem1d((UInt8(1),Int8(1)),"NN",Int8(0),Int8(-1)))==enc(neumann_fem1d([1,1],"NN",0,-1))
end
