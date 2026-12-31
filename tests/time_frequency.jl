using Test
include("../julia/time_frequency.jl")
using .TimeFrequency
arr(s)=parse.(Float64,split(s,','))
sc(v)=maximum(abs,v)==0 ? 1. : maximum(abs,v)
close(a,b,s)=length(a)==length(b)&&all(abs.(a.-b).<=3e-10*s+nextfloat(0.))
flat(v)=collect(Iterators.flatten(v))
@testset "time-frequency independent fixtures" begin
 for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
    startswith(basename(f),"time-frequency-")||continue
    for line in eachline(f)
        x=split(line,'|')
        if x[1]=="C"
            a,b=arr(x[3]),arr(x[4]);g=x[2]=="1" ? circular_convolution(a,b) : linear_convolution(a,b);@test close(g.samples,arr(x[5]),sc(a)*sc(b));continue
        end
        a=arr(x[2]);L,H,F=parse.(Int,x[3:5]);fs=parse(Float64,x[6]);kind,boundary=x[7:8];center=x[9]=="1";g=stft(a,L,H,F,fs,kind,boundary,center)
        @test g.starts==arr(x[11]);@test close(flat(flat(g.frames)),arr(x[12]),sc(a));pow=arr(x[13]);den=arr(x[14]);@test close(flat(g.power),pow,sc(pow));@test close(flat(g.density),den,sc(den))
        @test all(f->all(k->f[k+1][1]==f[mod(-k,F)+1][1]&&f[k+1][2]==-f[mod(-k,F)+1][2],0:F-1),g.frames)
        if x[10]=="1"
            inv=inverse_stft(g.frames,length(a),L,H,F,fs,kind,boundary,center);cov=arr(x[15]);@test close(inv.samples,a,sc(a));@test close(inv.coverage,cov,sc(cov))
        else
            @test_throws ArgumentError inverse_stft(g.frames,length(a),L,H,F,fs,kind,boundary,center)
        end
    end
 end
end
@testset "units and guards" begin
 tm=stft([1,2,3,4,5],4,2,8,10);@test tm.starts==[-2,0,2];@test close(tm.times,[-.05,.15,.35],1);@test close(tm.frequencyHz,[0,1.25,2.5,3.75,5],5)
 s=stft([1,-1,1,-1],4,4,4,16,"rectangular","valid",false);@test s.frames[1]==[(0.,0.),(0.,0.),(1.,0.),(0.,0.)];@test close(s.power[1],[0,0,1],1);@test close(s.density[1],[0,0,.25],1);@test s.frequencyHz==[0,4,8]
 one=stft([1e-150],1,1,4096,1e-12,"rectangular");@test close([one.density[1][1]],[1e-288],1e-288);@test close(inverse_stft(one.frames,1,1,1,4096,1e-12,"rectangular").samples,[1e-150],1e-150)
 x=[cos(2pi*2*j/8+.3) for j in 0:7];a=stft(x,8,8,8,8,"rectangular","valid",false);b=stft(x,8,8,16,8,"rectangular","valid",false)
 @test close(flat(a.frames[1]).*8,flat(b.frames[1][1:2:end]).*16,8);@test close([sum(a.power[1]),sum(b.power[1])],[.5,.5],1)
 dc=stft([1e100,1,-1e100],3,3,3,1,"rectangular","valid",false);@test dc.frames[1][1][1]==1/3
 aa=[cos(2pi*3*j/16+.2) for j in 0:15];bb=[cos(2pi*19*j/16+.2) for j in 0:15];@test close(flat(stft(aa,8,4,8,16).power),flat(stft(bb,8,4,8,16).power),1)
 c=linear_convolution([1e100,1,-1e100],[1,1,1]);@test c.samples[3]==1;@test c.directReference&&c.corrections>0
 big=linear_convolution(ones(300),ones(300));@test !big.directReference&&big.referenceResidual===nothing;@test close([big.samples[300]],[300],300)
 @test frame_window(UInt8(1))==[1.]
 for x in (Float64[],[NaN],[true],[1e-151],[big"1e-300"])
   @test_throws ArgumentError stft(x,1,1)
 end
 for args in ((0,1,1,1.),(1,0,1,1.),(2,1,1,1.),(1,1,257,1.),(1,1,1,Inf),(typemin(Int),1,1,1.),(1,typemax(UInt),1,1.))
   @test_throws ArgumentError stft([1],args...)
 end
 @test_throws ArgumentError stft([1],1,1,1,1,"bad")
 @test_throws ArgumentError stft([1],1,1,1,1,"hann","valid",true)
 @test_throws ArgumentError stft(ones(1000),2048,1,4096)
 @test_throws ArgumentError circular_convolution([1],[1,2])
 @test_throws ArgumentError circular_convolution(ones(257),ones(257))
 @test_throws ArgumentError inverse_stft([],2,2,1)
 @test_throws ArgumentError inverse_stft([[(1.,1.)]],1,1,1)
 g=stft([1,2,3],3,1,4,1,"rectangular");r=g.frames[1][2];g.frames[1][2]=(r[1]+1e-14,r[2]);@test_throws ArgumentError inverse_stft(g.frames,3,3,1,4,1,"rectangular")
 @test stft([typemin(Int64)],UInt8(1),UInt8(1)).frames[1][1][1]==Float64(typemin(Int64))
 @test stft([typemax(UInt64)],1,1).frames[1][1][1]==Float64(typemax(UInt64))
end
