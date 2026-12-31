using Test
include("../julia/complex_schmidt.jl")
using .ComplexSchmidt
vecnum(s)=parse.(Float64,split(s,","))
vecint(s)=parse.(Int,split(s,","))
flatten(v)=reduce(vcat,v)
flatten3(v)=flatten(flatten(v))
close(a,b)=length(a)==length(b)&&all(abs.(a.-b).<=5e-12.*max.(1,abs.(b)))
@testset "Independent exact complex Schmidt oracle" begin
for k in 1:3
    for line in eachline(joinpath(@__DIR__,"linear-algebra/complex-schmidt-fixtures-"*string(k)*".txt"))
        f=split(line,"|");n=parse(Int,f[1]);raw=vecint(f[2]);a=[(raw[2*((i-1)*n+j)-1],raw[2*((i-1)*n+j)]) for i in 1:2,j in 1:n]
        x=complex_schmidt(a)
        @test flatten3(x.gramA)==vecint(f[3])
        @test flatten3(x.gramB)==vecint(f[4])
        @test x.normSquared==parse(Int,f[5])
        @test x.determinantNumerator==x.minorSquareSum==parse(Int,f[6])
        @test x.discriminant==parse(Int,f[7])
        @test x.rank==parse(Int,f[8])
        @test x.repeatedSpectrum==(f[9]=="1")
        @test x.purity==f[10]
        @test close(x.probabilities,vecnum(f[11]))
        @test close([x.entropyNats],[parse(Float64,f[12])])
        @test close(flatten3(x.left),vecnum(f[13]))
        @test close(flatten(x.right[1]),vecnum(f[14]))
        @test f[15]=="-" ? x.right[2]===nothing : close(flatten(x.right[2]),vecnum(f[15]))
        @test close(flatten3(x.rankOne),vecnum(f[16]))
        @test close(flatten3(x.reconstructed),raw./sqrt(x.normSquared))
        @test x.certificateValid&&x.fullResidualSquared<=1e-24
    end
end
end
@testset "Typed bounds and domain" begin
    @test complex_schmidt([(Int8(1),UInt8(2));(UInt8(2),Int8(1));;]).rank==1
    for a in [zeros(Int,0,0),[(0,0);(0,0);;],[(17,0);(1,0);;],[(typemax(UInt),0);(1,0);;],[(typemin(Int),0);(1,0);;],[(true,0);(1,0);;],[(1.,0);(1,0);;]]
        @test_throws ArgumentError complex_schmidt(a)
    end
end
