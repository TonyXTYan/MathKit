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

@testset "Resolved small residuals and cardinal components" begin
    x=1e100;a=prevfloat(1.);p=1-a
    relative(v,w)=abs(v/w-1)<3e-12
    @test relative(high_pass([x],a)[1],p*x)
    @test relative(high_pass(fill(x,128),.5)[end],x*2.0^-128)
    @test relative(high_pass([x,0.],1e-12)[2],-(1-1e-12)*1e-12*x)
    @test relative(high_pass([x,0.],a)[2],-p*a*x)
    r=filter_response(a,.5)
    @test relative(r.high.x,2p/(1+p))
    @test r.high.y==0
    @test relative(filter_response(a,.125).high.x,3.25176795283269e-17)
    tiny=filter_response(1e-12,1e-162);t=(1-1e-12)*2*pi*1e-162/1e-12
    @test relative(tiny.high.x,t*t+(2*(1-1e-12)*pi*1e-162/1e-12)*(pi*1e-162))
    @test relative(tiny.high.y,t)
    @test relative(filter_response(1e-12,-1e-162).high.y,-t)
    @test relative(tiny.low.y,-t)
    @test relative(filter_response(1e-12,-1e-162).low.y,t)
    ny=.5-2.0^-54;ny_imag=.2*.8*2*pi*2.0^-54/1.8^2
    @test relative(filter_response(.2,ny).high.y,ny_imag)
    @test relative(filter_response(.2,-ny).high.y,-ny_imag)
    @test relative(filter_response(.2,ny).low.y,-ny_imag)
    @test relative(filter_response(.2,-ny).low.y,ny_imag)
    @test relative(lock_in([0,1],.25+2.0^-54,0,.5).mixedX[2],-4*pi*2.0^-54)
    # Exact binary64 f=1/12 - 2^-56/3.
    f=1/12;step=2.0^-56
    sample(freq,j)=lock_in(vcat(zeros(j),x),freq,0.,.5)
    for sign in (-1,1)
        @test relative(sample(sign*f,3).mixedX[4],2*x*sin(2*pi*step))
        @test relative(sample(sign*f,6).mixedY[7],-sign*2*x*sin(2*pi*2*step))
        @test relative(sample(sign*f,9).mixedX[10],-2*x*sin(2*pi*3*step))
        @test relative(sample(sign*f,12).mixedY[13],sign*2*x*sin(2*pi*4*step))
        @test relative(sample(sign*(f+step),3).mixedX[4],-2*x*sin(2*pi*2*step))
        @test sample(sign*.25,3).mixedX[4]==0
        @test sample(sign*.25,4).mixedY[5]==0
        @test relative(sample(sign*.125,1).mixedX[2],sqrt(2)*x)
    end
    for l in (3,8)
        b=real_spectrum([x,1.,-x],1.,"rectangular",l).bins[1]
        @test relative(b.x,1/l)
        @test relative(b.amplitude,1/3)
        @test relative(b.power,1/(3l))
    end
    s=real_spectrum([1e-150,-1e-150],2.)
    @test relative(s.meanSquare,1e-300)
    @test relative(s.bins[2].power,1e-300)
    @test relative(s.bins[2].amplitude,1e-150)
    @test s.bins[2].y==0
    @test relative(lock_in([x,1.,-x],0.,0.,.5).coherent.x,2/3)
    q=lock_in([x,0.,-1.,0.,-x,0.,0.,0.],.25,0.,.5).coherent
    @test relative(q.x,.25)
    @test q.y==0
    @test relative(lock_in([1e-200],0.,0.,.5).coherent.amplitude,2e-200)
    @test alias_frequency(.5+2.0^-53,1.)==-.5+2.0^-53
    @test alias_frequency(-.5+2.0^-54,1.)==-.5+2.0^-54
    @test alias_frequency(-.5-2.0^-53,1.)==.5-2.0^-53
end
