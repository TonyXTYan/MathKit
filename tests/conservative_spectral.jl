using Test
include("../julia/conservative_spectral.jl")
using .ConservativeSpectral
nums(s)=parse.(Int,split(s,","))
pairs(s)=[collect(z) for z in Iterators.partition(nums(s),2)]
csv(a)=join(a,",")
flatten(a)=vcat(a...)
burg(r)=[r.maxSpeed,r.courant,csv(r.fluxes),csv(r.next),r.massBefore,r.massAfter,r.entropyBefore,r.entropyAfter,r.totalVariationBefore,r.totalVariationAfter]
alias(r)=[string(r.band),string(r.grid),csv(flatten(r.full)),csv(flatten(r.retained)),csv(flatten(r.aliased)),csv(flatten(r.difference)),string(r.collisionCount),string(Int(r.safePadding)),string(Int(r.aliasFree))]
close(x,y)=isfinite(x)&&abs(x-y)<=(abs(y)>=2.0^-1022 ? 3e-12*abs(y) : 2e-320)
@testset "Independent exact and analytic fixtures" begin
 for line in readlines(joinpath(@__DIR__,"fixtures/conservative-spectral.txt"))
  f=split(line,"|")
  if f[1]=="B"
   @test burg(burgers_rusanov_step(nums(f[2]),parse(Int,f[3]),parse(Int,f[4]),parse(Int,f[5])))==f[6:end]
  elseif f[1]=="A"
   @test alias(spectral_product_alias(pairs(f[2]),pairs(f[3]),parse(Int,f[4])))==f[5:end]
  else
   r=boundary_layer_profile(parse(Int,f[2]),parse(Int,f[3]),parse(Int,f[4]))
   @test [r.epsilon,r.layerStart,r.cellsPerLayer,string(r.fullCells)]==f[5:8]
   @test all(close(r.samples[i+1],v) for (i,v) in zip(nums(f[9]),parse.(Float64,split(f[10],","))))
   @test length(r.samples)==parse(Int,f[4])+1&&first(r.samples)==0&&last(r.samples)==1
   @test all(x->isfinite(x)&&0<=x<=1,r.samples)&&issorted(r.samples)
  end
 end
end
@testset "Bounds and representations" begin
 @test burgers_rusanov_step(UInt8[1,2],UInt8(1),Int8(1),UInt8(4))==burgers_rusanov_step([1,2],1,1,4)
 @test burgers_rusanov_step(big.([-8,8]),big(1),big(1),big(8))==burgers_rusanov_step([-8,8],1,1,8)
 @test spectral_product_alias([UInt8[1,0]],[Int8[2,-1]],UInt8(1))==spectral_product_alias([[1,0]],[[2,-1]],1)
 @test boundary_layer_profile(UInt8(1),Int16(2),UInt8(3)).samples==boundary_layer_profile(1,2,3).samples
 for args in [([-8,8],1,2,8),([0,9],1,0,1),([0,big(2)^500],1,0,1),([0,1],0,0,1)]
  @test_throws ArgumentError burgers_rusanov_step(args...)
 end
 @test_throws ArgumentError burgers_rusanov_step(Any[0,true],1,0,1)
 @test_throws ArgumentError spectral_product_alias([[17,0]],[[1,0]],1)
 @test_throws ArgumentError spectral_product_alias([[1,0],[1,0]],[[1,0],[1,0]],3)
 @test_throws ArgumentError boundary_layer_profile(0,1,2)
 @test_throws ArgumentError boundary_layer_profile(big(2)^500,1,2)
 a=[[0,0],[0,0],[1,0]]
 @test spectral_product_alias(a,a,3).aliased==[[1,0],[0,0],[0,0]]
 @test spectral_product_alias(a,a,4).aliasFree
end
