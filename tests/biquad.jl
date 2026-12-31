using Test
include("../julia/biquad.jl")
using .BiquadFilters
@testset "calibrated biquad" begin
 for row in eachline(joinpath(@__DIR__,"fixtures-biquad.txt"))
  k,f0,q,f,re,im,gd=split(row);f0,q,f,re,im=parse.(Float64,[f0,q,f,re,im]);r=biquad_response(k,f0,q,f)
  @test hypot(r.re-re,r.im-im)<=1e-10*max(1e-290,hypot(re,im))
  if gd=="null";@test isnothing(r.phase);@test isnothing(r.groupDelay);else;g=parse(Float64,gd);@test abs(r.groupDelay-g)<=1e-9*max(1,abs(g));end
 end
 s=("lowpass",.025,.707);m=biquad_metrics(s...,UInt16(2048));@test m.settled;@test m.noiseGain≈sum(abs2,m.impulse)
 @test filter_cascade(fill(1.,2048),[s,s])[end]≈1
 r=biquad_response(s...,.1);@test cascade_response([s,s],.1).groupDelay≈2*r.groupDelay
 x=[2cos(2*pi*.125*j+.3) for j=0:2047];l=filtered_lock_in(x,.125,0,[s,s]);@test l.coherent.x≈2cos(.3);@test l.coherent.y≈2sin(.3);@test isapprox(l.filtered[end].amplitude,2.,atol=2e-4)
 x=[cos(2*pi*(.125+1/256)*j) for j=0:2047];l=filtered_lock_in(x,.125,0,[s,s]);@test abs(cos(l.filtered[1601].phase-l.filtered[1537].phase))<1e-3
 @test biquad_response("notch",.1,16,nextfloat(.1)).magnitude>0
 @test_throws ArgumentError biquad("lowpass",.001,1)
 @test_throws ArgumentError biquad("lowpass",.1,true)
 @test_throws ArgumentError filter_cascade([1],[])
 @test_throws ArgumentError biquad_metrics(s...,typemin(Int))
 @test_throws ArgumentError biquad_metrics(s...,typemax(UInt))
 @test_throws ArgumentError biquad_metrics(s...,true)
 @test_throws ArgumentError filtered_lock_in([1.],0.,0.,[s])
end
