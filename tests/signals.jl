using Test
include("../julia/signals.jl")
using .Signals
near(a,b)=isapprox(a,b;atol=3e-12,rtol=3e-12)
q(v)=[v.x,v.y,v.amplitude]
function evaluate(kind,args)
    if kind=="spectrum"
        s=real_spectrum(parse.(Float64,args[4:end]),parse(Float64,args[2]),args[1],parse(Int,args[3]))
        @test near(sum(b.power for b in s.bins),s.meanSquare)
        return vcat([s.coherentGain,s.meanSquare],[[b.frequency,b.x,b.y,b.amplitude,b.power] for b in s.bins]...)
    end
    a=parse.(Float64,args)
    if kind=="filter";return vcat(low_pass(a[3:end],a[1],a[2]),high_pass(a[3:end],a[1]));end
    if kind=="alias";return [alias_frequency(a...)];end
    if kind=="response";r=filter_response(a...);return [r.low.x,r.low.y,r.high.x,r.high.y,r.noiseGain];end
    if kind=="lockin";r=lock_in(a[4:end],a[1:3]...);return vcat(r.mixedX,r.mixedY,q.(r.filtered)...,q(r.coherent));end
    error(kind)
end
@testset "Independent symbolic fixtures" begin
    for line in eachline(joinpath(@__DIR__,"analysis/signal-fixtures.txt"))
        kind,args,expected=split(line,"|")
        got=evaluate(kind,split(args,","));want=parse.(Float64,split(expected,","))
        @test length(got)==length(want)
        @test all(near.(got,want))
    end
end
@testset "Calibration and filter response" begin
    f=3/32;phase=.42;ref=-.30;x=[2.5*cos(2*pi*f*j+phase+ref) for j in 0:31]
    r=lock_in(x,f,ref,.2)
    @test near(r.coherent.amplitude,2.5)
    @test near(r.coherent.phase,phase)
    @test near(lock_in(x,4/32,ref,.2).coherent.amplitude,0)
    s=real_spectrum(x,32,"hann");z=real_spectrum(x,32,"hann",64)
    @test near(s.bins[4].amplitude,2.5)
    @test near(z.bins[7].amplitude,2.5)
    @test near(z.meanSquare,s.meanSquare)
    @test near(sum(b.power for b in z.bins),z.meanSquare)
    a=.2;f=.125;r=filter_response(a,f);x=[cos(2*pi*f*j) for j in 0:511]
    y=low_pass(x,a);t=2*pi*f*511
    @test near(y[end],r.low.x*cos(t)-r.low.y*sin(t))
    @test near(sum(abs2,low_pass(vcat(1,zeros(511)),a)),r.noiseGain)
    @test near(low_pass([2.,2.,2.],.25)[3],2*(1-.75^3))
    @test_throws ArgumentError window_weights(0)
    @test_throws ArgumentError window_weights(2,"other")
    @test_throws ArgumentError real_spectrum([1,2],8,"hann",1)
    @test_throws ArgumentError real_spectrum([1],0)
    @test_throws ArgumentError low_pass([1],0)
    @test_throws ArgumentError lock_in([1],.6,0,.2)
    @test_throws ArgumentError lock_in([1],.2,4,.2)
    @test_throws ArgumentError alias_frequency(2^31,1)
    @test alias_frequency(-1e-100,1)==-1e-100
    @test alias_frequency(-4,8)==4
    @test_throws ArgumentError filter_response(1e-13,0)
end
@testset "Finite white-noise ensemble" begin
    n=10;a=.25
    y=[low_pass([isodd(mask>>j) ? 1. : -1. for j in 0:n-1],a)[end] for mask in 0:2^n-1]
    @test near(sum(y)/length(y),0)
    @test near(sum(abs2,y)/length(y),filter_response(a,0).noiseGain*(1-(1-a)^(2*n)))
end
