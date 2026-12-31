using Test
include("../julia/finite_channel.jl")
using .FiniteChannel
const rows=[split(l,'\t') for f in sort(filter(x->startswith(basename(x),"finite-channel-"),readdir(joinpath(@__DIR__,"fixtures");join=true))) for l in eachline(f) if !startswith(l,"#")]
iv(s)=parse.(Int,split(s,','))
ov(s)=[x=="null" ? nothing : parse(Float64,x) for x in split(s,',')]
mat(s)=[iv(r) for r in split(s,';')]
function near(x,y)
    @test y===nothing ? x===nothing : x!==nothing&&abs(x-y)<=2e-11*max(1e-20,abs(y))
end
function cmp(a,b)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y);end
end
@testset "460 independent channel/coding references" begin
    @test length(rows)==460
    for z in rows
        t=z[1];a=z[2:end]
        if t=="I"
            r=finite_channel_information(iv(a[1]),mat(a[2]));@test r.jointTicks==mat(a[3]);@test r.outputTicks==iv(a[4]);@test r.jointTotal==parse(Int,a[5]);cmp([r.inputEntropy,r.outputEntropy,r.conditionalEntropy,r.mutualInformation],ov(a[6]));cmp(r.rowDivergences,ov(a[7]));near(r.upperBound,ov(a[8])[1]);@test r.lowerBound==r.mutualInformation
        elseif t=="C"
            W=mat(a[1]);N=parse(Int,a[2]);r=binary_channel_capacity_grid(W,N);lo,hi,C=ov(a[3]);cmp([r.lowerBound,r.upperBound],[lo,hi]);@test r.lowerBound<=C+1e-14&&r.upperBound>=C-1e-14;@test r.examined==N+1;@test sum(r.lowerPriorTicks)==N;@test sum(r.upperPriorTicks)==N;near(finite_channel_information(r.lowerPriorTicks,W).lowerBound,r.lowerBound);near(finite_channel_information(r.upperPriorTicks,W).upperBound,r.upperBound);@test r.dualGap==r.upperBound-r.lowerBound
        elseif t=="E"
            @test secded_encode(parse(Int,a[1]))==parse(Int,a[2])
        elseif t=="D"
            r=secded_decode(parse(Int,a[1]));b=ov(a[2]);@test r.status==["clean","correctedSingle","detectedDouble"][Int(b[1])+1];@test [r.syndrome,r.overallParity,r.corrected,r.correctedPosition,r.data]==b[2:end]
        else;error(t);end
    end
end
@testset "592 SECDED cases and typed guards" begin
    count=0
    for d=0:15
        w=secded_encode(UInt8(d));@test secded_decode(w).data==d;count+=1
        for i=0:7
            r=secded_decode(xor(w,1<<i));@test (r.status,r.corrected,r.correctedPosition,r.data)==("correctedSingle",w,i+1,d);count+=1
            for j=i+1:7
                q=secded_decode(xor(w,(1<<i)|(1<<j)));@test (q.status,q.corrected,q.data)==("detectedDouble",nothing,nothing);count+=1
            end
        end
    end
    @test count==592
    r=finite_channel_information(UInt8[1,0],[UInt8[1,0],UInt8[0,1]]);@test r.mutualInformation==0&&r.upperBound===nothing&&r.rowDivergences==[0,nothing]
    @test finite_channel_information([999,1],[[500,500],[501,499]]).mutualInformation>0
    @test finite_channel_information([1,999],[[1,999],[1,999]]).mutualInformation==0
    @test secded_decode(xor(secded_encode(0),7)).data!=0
    @test binary_channel_capacity_grid([Int8[1,0],Int8[0,1]],UInt8(100)).grid==100
    @test_throws ArgumentError finite_channel_information([1],[[0]])
    @test_throws ArgumentError finite_channel_information([1,1],[[1,0],[1,1]])
    @test_throws ArgumentError finite_channel_information([1000,1],[[1],[1]])
    @test_throws ArgumentError finite_channel_information([1],[[1001]])
    @test_throws ArgumentError finite_channel_information([true],[[1]])
    @test_throws ArgumentError finite_channel_information([1],[[typemin(Int64)]])
    @test_throws ArgumentError finite_channel_information([typemax(UInt64)],[[1]])
    @test_throws ArgumentError binary_channel_capacity_grid([[1]],100)
    @test_throws ArgumentError binary_channel_capacity_grid([[1],[1]],typemax(UInt64))
    @test_throws ArgumentError secded_encode(16)
    @test_throws ArgumentError secded_decode(256)
    @test_throws ArgumentError secded_decode(1.2)
end
