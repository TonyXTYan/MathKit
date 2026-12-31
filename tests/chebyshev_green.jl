using Test
include("../julia/chebyshev_green.jl")
using .ChebyshevGreen
const rows=[split(l,'\t') for f in sort(filter(x->startswith(basename(x),"chebyshev-green-"),readdir(joinpath(@__DIR__,"fixtures");join=true))) for l in eachline(f) if !startswith(l,"#")]
vec(s)=Float64.(parse.(BigFloat,split(s,',')))
mat(s)=[vec(r) for r in split(s,';')]
at(s)=Float64(parse(BigFloat,s))
normscale(v)=maximum(abs,v)==0 ? 1. : maximum(abs,v)
function near(x,y,s=1.,t=2e-10)
    @test isfinite(x)&&abs(x/s-y/s)<=t*max(1,abs(y/s))
end
function relative(x,y)
    @test y==0 ? x==0 : abs(x-y)<=max(8nextfloat(0.),2e-11*abs(y))
end
function cmp(a,b,s,t)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y,s,t);end
end
@testset "282 independent Chebyshev, BVP and Green cases" begin
    @test length(rows)==282
    for z in rows
        t=z[1];a=z[2:end]
        if t=="M"
            g=chebyshev_lobatto(parse(Int,a[1]));cmp(g.nodes,vec(a[2]),1,2e-15)
            for (m,s) in [(g.D,a[3]),(g.D2,a[4])],(r,q) in zip(m,mat(s));cmp(r,q,1,2e-11);end
        elseif t=="D"
            r=chebyshev_differentiate(vec(a[3]),parse(Int,a[2]));q=vec(a[4]);cmp(r.derivative,q,normscale(q),2e-9)
        elseif t=="B"
            N=parse(Int,a[1]);k=at(a[2]);l=at(a[3]);z=at(a[4]);r=chebyshev_dirichlet_bvp(vec(a[5]),l,z,k);q=vec(a[6]);@test r.resolved;cmp(r.values,q,normscale(q),2e-9);@test (r.values[1],r.values[end])==(l,z)
            @test r.conditionEstimate>=1-1e-12&&r.conditionIndicator<=1e-3&&r.backwardResidual<=64*(N+1)*eps()&&r.equationResidual<=1e-7&&r.correctionVisibility<=1e-6&&r.boundaryLiftVisibility<=1e-6&&r.parentBackwardError<=64*(N-1)*eps()
            layer=k==0 ? nothing : count(x->1+x<=1/k,r.nodes[2:N]);@test r.boundaryLayerNodes==layer;@test r.boundaryLayerWarning==(k>1&&layer<4)
        elseif t=="G"
            relative(dirichlet_green(at.(a[1:3])...),at(a[4]))
        elseif t=="J"
            r=green_derivative_jump(at.(a[1:2])...);q=vec(a[3]);relative(r.leftDerivative,q[1]);relative(r.rightDerivative,q[2]);near(r.jump,-1,1,2e-15)
        elseif t=="L"
            relative(dirichlet_homogeneous_lift(at.(a[1:4])...),at(a[5]))
        else;error(t);end
    end
end
@testset "coarse continuum warning and typed guards" begin
    r=chebyshev_dirichlet_bvp(UInt8[0,0,0],UInt8(1),Int8(1),64);@test r.resolved&&r.boundaryLayerWarning&&r.equationResidual<1e-12&&r.values[2]>1e-4;relative(dirichlet_homogeneous_lift(0,1,1,64),3.207621781097276e-28)
    a=chebyshev_dirichlet_bvp(zeros(65),1,1,64);@test a.resolved&&abs(a.values[33]-dirichlet_homogeneous_lift(0,1,1,64))<1e-10
    cmp(chebyshev_differentiate([1e16,1e16+2,1e16+4],UInt8(1)).derivative,[2,2,2],1,1e-14);cmp(chebyshev_differentiate([1e16,1e16+2,1e16+4],2).derivative,[0,0,0],1,1e-14)
    relative(dirichlet_homogeneous_lift(1e-20,-1e100,1e100,1),8.509181282393215e79);relative(dirichlet_homogeneous_lift(1e-300,-1e100,1e100,2.0^-200),1e-200);relative(dirichlet_homogeneous_lift(-1+eps(),0,1,64),7.31065873834045e-70)
    @test_throws ArgumentError dirichlet_homogeneous_lift(.8071355071014369,1e100,-1.3538931752919413e55,64)
    @test !chebyshev_dirichlet_bvp([0,1,0],1e100,1e100,0).resolved
    @test !chebyshev_dirichlet_bvp(zeros(5),1e16,1e16+2,0).resolved
    r=chebyshev_dirichlet_bvp(zeros(3),-1e100,1e100,0);@test r.resolved&&r.values==[-1e100,0,1e100]
    @test_throws ArgumentError chebyshev_lobatto(typemax(UInt64))
    @test_throws ArgumentError chebyshev_lobatto(typemin(Int64))
    @test_throws ArgumentError chebyshev_lobatto(true)
    @test_throws ArgumentError chebyshev_differentiate([1,2,3],3)
    @test_throws ArgumentError chebyshev_dirichlet_bvp([0,0,0],0,0,65)
    @test_throws ArgumentError chebyshev_dirichlet_bvp([0,1e-101,0],0,0,0)
    @test_throws ArgumentError dirichlet_green(1.0001,0,1)
    @test_throws ArgumentError dirichlet_green(0,0,2.0^-201)
    @test_throws ArgumentError green_derivative_jump(1,1)
    @test_throws ArgumentError dirichlet_homogeneous_lift(0,Inf,0,1)
end
