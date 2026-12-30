using Test
include("../julia/csr_spectral.jl")
using .CsrSpectral
function unpack(a)
    n,m,k=Int.(a[1:3]);o=4+n
    (rows=n,cols=m,rowPtr=Int.(a[4:o]),columns=Int.(a[o+1:o+k]),values=Int.(a[o+k+1:o+2*k])),a[o+2*k+1:end]
end
pack(a)=[a.rows,a.cols,length(a.values),a.rowPtr...,a.columns...,a.values...]
@testset "CSR exact and iterative" begin
    for line in eachline(joinpath(@__DIR__,"linear-algebra/csr-exact-fixtures.tsv"))
        op,args,want=split(line,'\t');a,rest=unpack(parse.(Int,split(args,',')));w=parse.(BigInt,split(want,','))
        if op=="matvec"
            got=csr_matvec_exact(a,rest)
        elseif op=="transpose"
            got=pack(csr_transpose_exact(a))
        else
            r=csr_rayleigh_certificate(a,rest);got=[r.rayleigh;r.residualSquared;r.normSquared;Int(r.exactEigenpair);r.lower;r.upper;r.image]
        end
        @test got==w
    end
    for line in eachline(joinpath(@__DIR__,"linear-algebra/csr-numeric-fixtures.tsv"))
        op,args,meta,want,tol=split(line,'\t');a,rest=unpack(parse.(Float64,split(args,',')));status,it,lo,hi=split(meta,',')
        r=op=="power" ? csr_power_sequence(a,Int.(rest[2:end]),Int(rest[1])) : csr_conjugate_gradient(a,Int.(rest[3:end]),Int(rest[1]),rest[2])
        @test (r.status,r.iterations,r.lower,r.upper)==(status,parse(Int,it),parse(Int,lo),parse(Int,hi))
        got=op=="power" ? [r.vector;[v for t in r.trace for v in (t.rayleigh,t.residual)]] : [r.solution;[v for t in r.trace for v in (t.residual,t.errorBound)]]
        w,e=parse.(Float64,split(want,',')),parse.(Float64,split(tol,','))
        @test length(got)==length(w)
        for (u,v,t) in zip(got,w,e)
            @test abs(u-v)<=t
        end
    end
    a=(rows=2,cols=2,rowPtr=[0,2,4],columns=[0,1,0,1],values=[2,1,1,2])
    b=canonical_csr(a);b.values[1]=0;@test a.values[1]==2
    for change in ((rows=0,),(rowPtr=[0,3,2],),(rowPtr=[1,2,4],),(columns=[0,0,0,1],),(columns=[1,0,0,1],),(columns=[0,2,0,1],),(values=[2,0,1,2],),(values=[2,1.1,1,2],),(values=[2,NaN,1,2],),(rows=true,),(columns=Any[0,1,0,true],))
        @test_throws ArgumentError canonical_csr(merge(a,change))
    end
    @test_throws ArgumentError csr_rayleigh_certificate(a,[0,0])
    @test_throws ArgumentError csr_rayleigh_certificate(merge(a,(values=[2,1,2,2],)),[1,1])
    @test_throws ArgumentError csr_rayleigh_certificate(merge(a,(values=[1001,1,1,2],)),[1,1])
    @test_throws ArgumentError csr_power_sequence(a,[1,1],129)
    @test_throws ArgumentError csr_power_sequence(a,[0,0],1)
    @test_throws ArgumentError csr_power_sequence(a,[1,1],true)
    @test_throws ArgumentError csr_conjugate_gradient(merge(a,(values=[1,1,1,2],)),[1,2],3,1e-8)
    @test_throws ArgumentError csr_conjugate_gradient(a,[1,2],3,0)
    @test_throws ArgumentError csr_conjugate_gradient(a,[1,2],3,NaN)
    @test csr_matvec_exact((rows=2,cols=3,rowPtr=[0,0,0],columns=Int[],values=Int[]),[1,2,3])==[0,0]
end
