using Test
include("../julia/distribution_haar.jl")
using .DistributionHaar
@testset "Exact distribution and Haar" begin
    for line in eachline(joinpath(@__DIR__,"analysis/distribution-haar-fixtures.tsv"))
        op,args,want=split(line,'\t');a=parse.(Int,split(args,','));w=parse.(BigInt,split(want,','))
        if op=="delta"
            got=polynomial_delta_pair(a[4:end],a[1:3]...)
        elseif op=="box"
            r=polynomial_box_pair(a[5:end],a[1:4]...);got=[r.pair;r.delta;r.error;r.bound]
        elseif op=="jump"
            r=polynomial_weak_jump(a[7:end],a[1:6]...);got=[r.negativeIntegral;r.jump;r.boundary]
        elseif op=="haar"
            c=finite_haar_analyze(a);got=[c;finite_haar_energy(c);finite_haar_synthesize(c).valuesScaled]
        elseif op=="threshold"
            r=finite_haar_threshold(a[2:end],a[1]);got=[r.coefficients;r.removed;r.removedEnergy;finite_haar_synthesize(r.coefficients).valuesScaled]
        else
            r=finite_haar_synthesize(a);got=[r.scale;r.valuesScaled;finite_haar_energy(a)]
        end
        @test got==w
    end
    @test polynomial_delta_pair([0,1],0,1,1)==[-1,1]
    @test polynomial_box_pair([0,0,1],0,1,2)==(pair=[1,12],delta=[0,1],error=[1,12],bound=[1,12])
    @test polynomial_weak_jump([1],-1,0,1,1,0,1)==(negativeIntegral=[0,1],jump=[1,1],boundary=[-1,1])
    @test finite_haar_threshold([0,2,0,0],1)==(coefficients=[0,2,0,0],removed=0,removedEnergy=0)
    @test finite_haar_synthesize([1,0])==(scale=2,valuesScaled=[1,1])
    @test_throws ArgumentError polynomial_delta_pair(Int[],0,1)
    @test_throws ArgumentError polynomial_delta_pair([1001],0,1)
    @test_throws ArgumentError polynomial_delta_pair([1],0,0)
    @test_throws ArgumentError polynomial_delta_pair([1],5,1)
    @test_throws ArgumentError polynomial_delta_pair([1],0,1,7)
    @test_throws ArgumentError polynomial_box_pair([1],0,0,1)
    @test_throws ArgumentError polynomial_box_pair([1],0,2,1)
    @test_throws ArgumentError polynomial_weak_jump([0],0,0,1,1,0,1)
    @test_throws ArgumentError finite_haar_analyze([1,2,3])
    @test_throws ArgumentError finite_haar_analyze([1.5])
    @test_throws ArgumentError finite_haar_analyze([1000001])
    @test_throws ArgumentError finite_haar_synthesize([0,2000001])
    @test_throws ArgumentError finite_haar_threshold([1],-1)
    @test_throws ArgumentError finite_haar_threshold([1],32000001)
end

@testset "Bounded integer representations" begin
    for T in (UInt,UInt8,Int8,Int16,BigInt,Int)
        for den in (1,7,31), k in (0,1,2,6)
            p=T.([1,2,3]);x=T(den);d=T(den);h=T(1)
            @test polynomial_delta_pair(p,x,d,T(k))==polynomial_delta_pair(Int.(p),den,den,k)
            @test polynomial_box_pair(p,x,h,d,T(k))==polynomial_box_pair(Int.(p),den,1,den,k)
            @test polynomial_weak_jump(p,T(0),x,T(2den),d,T(1),T(2))==
                  polynomial_weak_jump(Int.(p),0,den,2den,den,1,2)
        end
        @test finite_haar_threshold(T.([4,2,1,0]),T(1))==finite_haar_threshold([4,2,1,0],1)
        @test_throws ArgumentError polynomial_delta_pair([1],T(0),T(0),T(0))
        @test_throws ArgumentError polynomial_box_pair([1],T(0),T(1),T(0),T(0))
        @test_throws ArgumentError polynomial_weak_jump([1],T(0),T(1),T(2),T(0),T(0),T(1))
        @test_throws ArgumentError polynomial_delta_pair([1],T(0),T(1),T(7))
        @test_throws ArgumentError polynomial_box_pair([1],T(0),T(2),T(1),T(0))
        @test_throws ArgumentError polynomial_weak_jump([1],T(0),T(0),T(1),T(1),T(0),T(1))
    end
    for d in (UInt(1024),UInt16(1024),BigInt(1024),Int16(1024))
        @test polynomial_delta_pair([0,0,1],-4096,d,UInt(1))==[8,1]
        @test polynomial_box_pair([0,0,1],-4096,UInt(1024),d,0)==polynomial_box_pair([0,0,1],-4096,1024,1024,0)
        @test polynomial_weak_jump([0,1],-4096,0,4096,d,-1000,1000)==polynomial_weak_jump([0,1],-4096,0,4096,1024,-1000,1000)
    end
    for d in (-1,UInt(1025),typemax(UInt),big(2)^100,-big(2)^100)
        @test_throws ArgumentError polynomial_delta_pair([1],0,d,0)
        @test_throws ArgumentError polynomial_box_pair([1],0,1,d,0)
        @test_throws ArgumentError polynomial_weak_jump([1],0,1,2,d,0,1)
    end
    for a in (typemax(UInt),big(2)^100,-big(2)^100)
        @test_throws ArgumentError polynomial_delta_pair([1],a,1,0)
        @test_throws ArgumentError polynomial_box_pair([1],a,1,1,0)
        @test_throws ArgumentError polynomial_weak_jump([1],0,a,2,1,0,1)
        @test_throws ArgumentError finite_haar_threshold([1],a)
    end
end
