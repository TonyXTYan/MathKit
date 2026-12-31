using Test
include("../julia/elementary_calculus.jl")
using .ElementaryCalculusBackend
function close(a,b)
    @test b===nothing ? a===nothing : a!==nothing&&abs(a-b)<=2e-12*max(1e-300,abs(b))
end
@testset "elementary calculus" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/elementary-calculus.txt"))
        k,raw,out=split(line,"|");a=split(raw,",");b=[x=="-" ? nothing : parse(Float64,x) for x in split(out,",")]
        f(i)=parse(Float64,a[i]);n(i)=parse(Int,a[i])
        if k=="I";r=elementary_integral(a[1],f(2),f(3));close(r.value,b[1])
        elseif k=="V";r=affine_washer_volume(f(1),[f(2),f(3)],[f(4),f(5)]);close(r.quadraticMean,b[1]);close(r.volume,b[2])
        elseif k=="P";r=power_improper_integral(f(1),f(2));close(r.partial,b[1]);close(r.total,b[2]);close(r.tail,b[3])
        elseif k=="T";r=elementary_taylor(a[1],f(2),n(3));@test abs(r.value-b[1])<=r.roundoffIndicator+2e-14*abs(b[1]);close(r.logRemainderBound,b[2]);close(r.reference,b[3])
        elseif k=="H";r=alternating_harmonic(n(1));close(r.partial,b[1]);close(r.limit,b[2]);close(r.remainderBound,b[3]);@test r.remainderSign==b[4]
        elseif k=="F";r=flat_taylor_counterexample(f(1));close(r.value,b[1]);close(r.logValue,b[2]);@test r.positive==(b[3]==1)
        elseif k=="G";r=geometric_series(f(1),n(2));close(r.partial,b[1]);close(r.total,b[2]);close(r.tail,b[3]);close(r.logAbsTail,b[4])
        else;error(k);end
    end
    for f in ["sin","cos"];@test !elementary_integral(f,-32.053442346937864,-13.20388642539883).relativeResolved;end
    close(elementary_integral("cos",-32.053442346937864,-13.20388642539883).value,2.206626163859953e-13)
    @test !elementary_taylor("sin",Float64(pi),23).relativeResolved
    @test elementary_taylor("sin",Float64(pi),13).relativeResolved
    for n in [UInt8(64),Int8(64),big(64)]
        @test elementary_taylor("cos",1,n)==elementary_taylor("cos",1,64)
        @test geometric_series(.9,n)==geometric_series(.9,64)
    end
    for n in (true,typemin(Int64),typemax(UInt64),big(2)^100)
        @test_throws ArgumentError elementary_taylor("sin",1,n)
        @test_throws ArgumentError geometric_series(.9,n)
    end
    @test_throws ArgumentError elementary_integral("cos",0,nextfloat(0.))
    @test_throws ArgumentError flat_taylor_counterexample(BigFloat("1e-1000"))
    @test_throws ArgumentError affine_washer_volume(1,[1,0],[0,1])
    @test_throws ArgumentError power_improper_integral(17,1)
    @test_throws ArgumentError elementary_taylor("sin",1,65)
    @test_throws ArgumentError alternating_harmonic(0)
    @test_throws ArgumentError geometric_series(2.1,1)
    @test_throws ArgumentError flat_taylor_counterexample(1e-141)
end
