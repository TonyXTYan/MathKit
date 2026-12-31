using Test
include("../julia/complex_qubit_channel.jl")
using .ComplexQubitChannel
readmat(x)=[[(let v=parse.(Int,split(z,':'));(v[1],v[2]) end) for z in split(r,',')] for r in split(x,';')]
row(r)=join([join(z,":") for z in r],",")
mat(a)=join(row.(a),";")
mats(a)=join(mat.(a),"!")
par(x)=x===nothing ? "-" : x ? "1" : "0"
state(q)=q===nothing ? ["-"] : [mat(q.inputNumerator),string(q.inputDenominator),mats(q.krausFactors),mat(q.outputNumerator),string(q.outputDenominator),mat(q.choiActionNumerator),par(q.realParentParity)]
fid(q)=[q.overlap,q.determinantProduct,par(q.exactZero),par(q.exactOne)]
function encode(q)
    v=[mat(q.completeness),mat(q.choiColumns),mat(q.choiNumerator),string(q.choiDenominator),mat(q.choiTraceOutNumerator)]
    append!(v,state(q.first));append!(v,state(q.second))
    append!(v,q.fidelity===nothing ? ["-"] : [fid(q.fidelity.input);fid(q.fidelity.output)])
    join(v,"|")
end
function value(x)
    v=parse.(Float64,split(x,'/'));length(v)==1 ? v[1] : v[1]/v[2]
end
@testset "exact complex qubit channel" begin
    lines=readlines(joinpath(@__DIR__,"fixtures/complex-qubit-channel.tsv"));@test length(lines)==98
    for l in lines
        d,a,k,b,e=split(l,'\t');q=qubit_channel_exact(readmat(a),readmat.(split(k,'!')),parse(Int,d),b=="-" ? nothing : readmat(b));@test encode(q)==e
        if q.fidelity!==nothing
            for v in (q.fidelity.input,q.fidelity.output)
                @test abs(v.squaredFidelity-value(v.overlap)-2sqrt(value(v.determinantProduct)))<1e-14
            end
        end
    end
    p=readmat("1:0;0:0");i=readmat("1:0,0:0;0:0,1:0");@test qubit_channel_exact(p,[i],1,p).fidelity.input.exactOne
    for args in (([],[i],1),(readmat("0:0;0:0"),[i],1),(p,[],1),(p,[i],2),(p,[i],0),(p,[i],401),(p,[i],1,[]),(p,[i],1,readmat("0:0;0:0")),([[(true,0)],[(0,0)]],[i],1),([[(typemin(Int),0)],[(0,0)]],[i],1),(p,fill(i,5),5))
        @test_throws ArgumentError qubit_channel_exact(args...)
    end
    @test encode(qubit_channel_exact([[(UInt8(1),Int8(0))],[(0,0)]],[i],UInt8(1)))==encode(qubit_channel_exact(p,[i],1))
end
