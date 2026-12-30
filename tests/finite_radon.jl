using Test
include("../julia/finite_radon.jl");using .FiniteRadon
arr(s)=parse.(Int64,split(s,','));rows(a,n)=[a[i:i+n-1] for i in 1:n:length(a)]
@testset "exact fixtures and disk chord" begin
 cases=0
 for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
    startswith(basename(f),"finite-radon-") || continue
    for line in eachline(f)
        cases+=1;q=split(line,'|');p=parse(Int,q[2])
        if q[1]=="fa"
            d=arr(q[3]);@test radon_forward(p,arr(q[4]),d)==rows(arr(q[6]),p);@test radon_adjoint(p,rows(arr(q[5]),p),d)==arr(q[7])
        elseif q[1]=="slice"
            @test radon_slice(p,arr(q[3]),parse(Int,q[4]),parse(Int,q[5]))==(frequency=arr(q[6]),projectionBuckets=arr(q[7]),imageBuckets=arr(q[7]))
        elseif q[1]=="rec"
            @test radon_reconstruct(p,rows(arr(q[4]),p),parse(Int,q[3]))==(numerators=arr(q[5]),denominator=parse(Int,q[6]),normalResidual=arr(q[8]),backprojection=arr(q[7]))
        else
            g=radon_disk(p,parse(Int,q[3]),parse(Int,q[4]));c=parse(Float64,q[6]);@test g.chordSquared==arr(q[5]);@test abs(g.chord-c)<=2e-14*max(c,1e-300)
        end
    end
 end
 @test cases==156
end
@testset "guards and typed inputs" begin
 @test radon_forward(UInt8(2),(Int8(-1),UInt8(2),Int8(3),UInt8(4)),(UInt8(0),Int8(2)))==radon_forward(2,[-1,2,3,4],[0,2])
 @test radon_disk(UInt8(5),Int8(-3),UInt8(2))==radon_disk(5,-3,2)
 for (p,x,d) in [(4,[0],[0]),(2,[0,0,0,0],[0,0]),(2,[0,0,0,0],[]),(2,[0,0,0,0],[3]),(2,[0,0,0,10001],[0]),(2,(0,0,0,true),[0]),(typemax(UInt),[0],[0]),(2,(0,0,0,typemin(Int)),[0])]
    @test_throws ArgumentError radon_forward(p,x,d)
 end
 @test_throws ArgumentError radon_adjoint(2,[[0,1000001]],[0])
 @test_throws ArgumentError radon_reconstruct(2,[[0,0]],0)
 @test_throws ArgumentError radon_slice(2,[0,0,0,0],0,2)
 @test_throws ArgumentError radon_disk(0,0,1)
 @test radon_disk(9,-9,1)==(chordSquared=[0,1],chord=0.)
 for p in (2,3,5,7)
    x=zeros(Int,p*p);y=copy(x);x[1]=1;y[2]=1
    @test radon_forward(p,x,[0])==radon_forward(p,y,[0])
    g=radon_reconstruct(p,[[1;fill(-1,p-1)] for _ in 1:p+1])
    @test g.numerators[1]*p==(2*p-1)*g.denominator
 end
end
