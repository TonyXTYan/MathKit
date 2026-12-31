using Test
include("../julia/euclidean_fbp.jl")
using .EuclideanFBP
vals(s)=parse.(Float64,split(s,','))
mat(a,n)=[a[i:i+n-1] for i in 1:n:length(a)]
flat(a)=collect(Iterators.flatten(a))
function cmp(a,b,indicator=Inf)
    @test length(a)==length(b)
    scale=maximum(abs,b)
    for (x,y) in zip(a,b)
        @test abs(x-y)<=2e-12scale
        @test abs(x-y)<=indicator
    end
end
@testset "Independent Euclidean projections and FBP" begin
 for l in eachline(joinpath(@__DIR__,"fixtures/euclidean-fbp.tsv"))
    f=split(l,'|')
    if f[1]=="d"
        v=disk_parallel_sinogram(vals.(split(f[6],';')),parse(Int,f[2]),parse(Int,f[3]),parse(Float64,f[4]),parse(Float64,f[5]));cmp(flat(v.projections),vals(f[7]))
    elseif f[1]=="f"
        v=ramp_filtered_projection(vals(f[2]),parse(Float64,f[3]),f[4],parse(Int,f[5]));cmp(v.filtered,vals(f[6]),v.roundoffIndicator);cmp(v.frequencyWeights,vals(f[7]));@test v.maxImaginary<=v.roundoffIndicator
    else
        v=parallel_filtered_backprojection(mat(vals(f[10]),parse(Int,f[2])),parse(Float64,f[4]),parse(Int,f[5]),parse(Float64,f[6]),parse(Float64,f[7]),f[8],parse(Int,f[9]))
        cmp(flat(v.filteredProjections),vals(f[11]));cmp(flat(v.image),vals(f[12]),v.roundoffIndicator);@test v.relativeResolved==[[abs(x)>1024v.roundoffIndicator for x in row] for row in v.image];@test v.fullAngle==(parse(Float64,f[7])==Float64(pi))
    end
 end
 v=disk_parallel_sinogram([(0,0,.125,1)],UInt8(8),UInt8(3),1);@test all(iszero,flat(v.projections));@test v.nearTangentCount==6
 q=disk_parallel_sinogram([(0,0,.4,1e50),(0,0,.4,-1e50),(0,0,.4,1e-50)],16,4,1);r=disk_parallel_sinogram([(0,0,.4,1e-50)],16,4,1);@test q.projections==r.projections
 z=parallel_filtered_backprojection([zeros(8) for _ in 1:3],1,8,.4);@test all(iszero,flat(z.image));@test z.roundoffIndicator==0
 @test_throws ArgumentError disk_parallel_sinogram([(.8,0,.2,1)],8,3,1)
 @test_throws ArgumentError disk_parallel_sinogram([],typemax(UInt128),3,1)
 @test_throws ArgumentError ramp_filtered_projection([1e-101;zeros(7)],1)
 @test_throws ArgumentError ramp_filtered_projection(fill(true,8),1)
 @test_throws ArgumentError ramp_filtered_projection(zeros(8),1,"bad")
 @test_throws ArgumentError parallel_filtered_backprojection([zeros(8),zeros(16)],1,8,.4)
 @test_throws ArgumentError parallel_filtered_backprojection([zeros(8),zeros(8)],1,128,1)
end
