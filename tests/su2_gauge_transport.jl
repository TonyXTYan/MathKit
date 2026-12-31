using Test
include("../julia/su2_gauge_transport.jl")
using .SU2GaugeTransport
ints(s)=parse.(Int,split(s,','))
q(s)=Tuple(ints(s))
qs(s)=s=="-" ? [] : q.(split(s,';'))
function es(s)
    [let f=split(r,':');(parse(Int,f[1]),parse(Int,f[2]),q(f[3])) end for r in split(s,';')]
end
tr(s)=s=="-" ? nothing : q(s)
@testset "Exact SU2 matrix references" begin
 for l in eachline(joinpath(@__DIR__,"fixtures/su2-gauge-transport.tsv"))
    f=split(l,'|')
    if f[1]=="m";@test su2_multiply(q(f[2]),q(f[3]))==q(f[4])
    elseif f[1]=="i";@test su2_inverse(q(f[2]))==q(f[3])
    elseif f[1]=="c"
        v=su2_cocycle(q(f[2]),q(f[3]),q(f[4]));@test v.composed==q(f[5]);@test v.consistent==(f[6]=="1")
    elseif f[1]=="t"
        v=su2_transport(es(f[2]),ints(f[3]));@test v.transport==q(f[4]);@test v.trace==tr(f[5]);@test v.factors==qs(f[6])
    else
        v=su2_gauge_certificate(es(f[2]),ints(f[3]),qs(f[4]))
        @test v.original.transport==q(f[5]);@test v.transformed.transport==q(f[6]);@test v.expected==q(f[6]);@test v.transformedEdges==es(f[7]);@test v.transformed.trace==tr(f[8]);@test v.transformed.factors==qs(f[9]);@test v.covariance;@test v.traceInvariant==(v.original.closed ? true : nothing)
    end
 end
 id=(1,0,0,0,1);p=id;qq=(3,4,0,0,5)
 for i in 1:11;p=su2_multiply(qq,p);end
 @test p[5]==5^11
 @test_throws ArgumentError su2_multiply(qq,p)
 @test_throws ArgumentError su2_inverse((typemin(Int128),0,0,0,1))
 @test_throws ArgumentError su2_inverse((typemax(UInt128),0,0,0,1))
 @test_throws ArgumentError su2_inverse((true,0,0,0,1))
 @test_throws ArgumentError su2_transport([(0,0,id)],[0])
 @test_throws ArgumentError su2_transport([(0,1,id),(1,0,id)],[0,1])
 @test_throws ArgumentError su2_transport([],UInt8[0,1])
 @test_throws ArgumentError su2_transport([],[typemax(UInt128)])
 @test_throws ArgumentError su2_gauge_certificate([(0,1,id)],[0],[id])
 @test su2_transport([],UInt8[15]).trace==(2,1)
 @test su2_multiply(Int8[0,1,0,0,1],UInt8[0,0,1,0,1])==(0,0,0,1,1)
end
