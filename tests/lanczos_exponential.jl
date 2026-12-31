using Test
include("../julia/LanczosExponential.jl")
using .LanczosExponential
nums(s,T=Float64)=parse.(T,split(s,','))
mat(v,n)=permutedims(reshape(v,n,n))
flat(a)=vec(permutedims(a))
near(x,y)=abs(x-y)<=1e-11*max(1,abs(x),abs(y))
norm2(v)=foldl(hypot,v;init=0.)
@testset "Taylor/Lanczos exact reference" begin
    for l in readlines(joinpath(@__DIR__,"fixtures/lanczos-exponential.tsv"))
        v=split(l,'|');n=parse(Int,v[2])
        if v[1]=="E"
            r=matrix_exp_taylor(mat(nums(v[6],Int),n),parse(Int,v[3]),parse(Int,v[4]),parse(Int,v[5]))
            @test r.argumentNormInfinity==v[7]
            @test r.tailBound==v[8]
            @test join(flat(r.matrix),",")==v[9]
            continue
        end
        A=mat(nums(v[4]),n);g=symmetric_lanczos(A,nums(v[5]),parse(Int,v[3]));e=nums(v[7]);m=g.basisDimension;S=A./g.scale
        @test g.scale==parse(Float64,v[6])
        @test m<=parse(Int,v[3])
        @test g.basisOrthogonality<1e-11&&g.ritzOrthogonality<1e-11&&g.projectedAsymmetry<1e-11
        for j in 1:m
            q=g.ritzVectors[:,j];theta=g.valuesScaled[j]
            exact=[Float64(sum(Rational{BigInt}(S[i,k])*Rational{BigInt}(q[k]) for k in 1:n)-Rational{BigInt}(theta)*Rational{BigInt}(q[i])) for i in 1:n]
            res=norm2(exact)
            @test abs(res-g.residualNormsScaled[j])<=3e-15*res
            @test minimum(abs.(theta.-e))<=g.spectralNeighborhoodScaled[j]+1e-11
            @test all(near(g.projected[i,j],sum(g.basis[:,i].*(S*g.basis[:,j]))) for i in 1:m)
        end
        m==n&&(@test all(near.(g.valuesScaled,e)))
    end
    b=1+2eps(Float64);r=symmetric_lanczos([1. b;b b*b],[b,-1.],2)
    @test r.stopReason=="near-breakdown"
    @test abs(r.residualNormsScaled[1]/2.693852775507012e-17-1)<1e-12
    @test symmetric_lanczos([1. 1e-100;1e-100 1.],[1.,0.],2).residualNormsScaled[1]==1e-100
    @test_throws ArgumentError symmetric_lanczos([1. 1e-100;1e-100 1.],[1.,1e-100],2)
    @test symmetric_lanczos([2. 0.;0. 3.],[1.,0.],2).stopReason=="computed-zero-residual"
    @test matrix_exp_taylor(Int8[0 1;0 0],UInt8(1),Int16(2),UInt8(4)).matrix==["1" "1/2";"0" "1"]
    for args in ((ones(Int,1,1),1,1,3),(ones(Int,1,1),1,3,3),(ones(Int,1,1),0,2,13),(reshape([true],1,1),0,2,1),(reshape([typemin(Int)],1,1),0,2,1),(reshape([typemax(UInt)],1,1),0,2,1))
        @test_throws ArgumentError matrix_exp_taylor(args...)
    end
    for args in (([1. 2.;3. 1.],[1.,0.],2),(ones(1,1),[0.],1),(ones(1,1),[1.],2),([1. 0.;0. 1e-101],[1.,0.],2),(ones(1,1),[true],1))
        @test_throws ArgumentError symmetric_lanczos(args...)
    end
end
