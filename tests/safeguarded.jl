using Test
include("../julia/safeguarded.jl")
using .Safeguarded
vec(s)=parse.(Float64,split(s,','))
root=[(x->x*x-2,x->2x),(x->cos(x)-x,x->-sin(x)-1),(x->x*x*x-7,x->3x*x),(x->exp(x)-3,exp),(x->x-.125,x->1.)]
quad=[x->x^4,x->x^5,sin,exp,x->1/(1+x*x),x->sin(4*pi*x)^2]
@testset "safeguarded numerical methods" begin
 for row in eachline(joinpath(@__DIR__,"fixtures-safeguarded.txt"))
  v=split(row,'|');k,a,b,c=v[1:4]
  if k=="R"
   lo,hi,j=vec(b);f,df=root[parse(Int,a)+1];r=root_bracket(f,lo,hi,["bisection","newton","secant"][Int(j)+1],df,1e-12,0,128);z=parse(Float64,c)
   @test r.status in ("sampledZero","widthReached");@test r.lo-2e-15<=z<=r.hi+2e-15;@test abs(r.estimate-z)<=2e-12;@test r.evaluations==length(r.trace)+2
  elseif k=="Q"
   lo,hi=vec(b);r=adaptive_simpson(quad[parse(Int,a)+1],lo,hi,1e-9,8193,20,1);@test r.status=="estimatedConverged";@test abs(r.value-parse(Float64,c))<2e-9;@test r.estimatedError<=1e-9;@test r.evaluations==4*r.acceptedPanels+1
  else
   f=k=="B" ? barycentric_interpolate : piecewise_linear;r=f(vec(a),vec(b),parse(Float64,c));z=parse(Float64,v[5]);@test abs(r.value-z)<=2e-9*max(1e-290,abs(z))
  end
 end
 r=root_bracket(x->(x-.5)^2,0,1);@test r.status=="noSignChange";@test !r.signBracket
 r=root_bracket(x->x<.3 ? -1 : 1,0,1,"secant",nothing,1e-12);@test r.status=="widthReached";@test r.residual==1
 r=root_bracket(x->x==1 ? -1 : 1,1,nextfloat(1.),"bisection",nothing,0);@test r.status=="stagnated";@test r.evaluations==2
 r=root_bracket(x->x==.5 ? NaN : x-.7,0,1);@test r.status=="invalidEvaluation";@test isnothing(r.trace[end].fx);@test r.signBracket
 r=root_bracket(x->x*x-2,0,2,"newton",x->0,0,0,UInt8(1));@test r.status=="iterationLimit";@test r.trace[1].used=="bisection"
 q=adaptive_simpson(quad[6],0,1,1e-9,8193,20,0);@test q.status=="estimatedConverged";@test abs(q.value)<1e-20
 q=adaptive_simpson(quad[6],0,1,1e-9,8193,20,1);@test abs(q.value-.5)<2e-9
 q=adaptive_simpson(exp,0,1,1e-15,UInt8(3));@test q.status=="evaluationLimit";@test isnothing(q.estimatedError);@test q.unresolvedPanels==1
 @test adaptive_simpson(exp,0,1,1e-15,8193,0).status=="depthLimit"
 q=adaptive_simpson(identity,1e16,1e16+6);@test q.status=="stagnated";@test isnothing(q.value)
 q=adaptive_simpson(x->x==.25 ? NaN : 1,0,1);@test q.status=="invalidEvaluation";@test isnothing(q.value)
 q=adaptive_simpson(x->1,1,1);@test q.value==0;@test q.evaluations==0
 for f in (barycentric_interpolate,piecewise_linear)
  @test f([0,4],[1e100,-3.333333333333333e99],3).value==1.2141680576410807e83
  @test f([0,1],[-1,1],.5).value==0
  @test_throws ArgumentError f([0,1e100],[0,1e100],nextfloat(0.))
  @test_throws ArgumentError f([0,0],[1,2],0)
 end
 @test_throws ArgumentError barycentric_interpolate([0,1e-10,1],[1,2,3],.5)
 @test_throws ArgumentError barycentric_interpolate([0,1,2],[-1,1,3],.5)
 @test_throws ArgumentError adaptive_simpson(identity,0,1,1e-8,typemax(UInt))
 @test_throws ArgumentError adaptive_simpson(identity,0,1,1e-8,typemin(Int))
 @test_throws ArgumentError adaptive_simpson(identity,0,1,1e-8,true)
end
