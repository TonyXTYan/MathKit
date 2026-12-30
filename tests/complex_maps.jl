using Test
include("../julia/complex_maps.jl")
using .ComplexMaps
near(a,b,tol=2e-11)=abs(a-b)<=tol*max(1,abs(b))
pairs(a)=[(a[i],a[i+1]) for i in 1:2:length(a)]
fmap(m)=[m.value...,m.derivative...]
function evaluate(k,a)
    p(i)=(a[i],a[i+1])
    if k=="add";return collect(complex_add(p(1),p(3)));end
    if k=="mul";return collect(complex_multiply(p(1),p(3)));end
    if k=="div";return collect(complex_divide(p(1),p(3)));end
    if k=="exp";return collect(complex_exp(p(1)));end
    if k=="sqrt";return collect(complex_sqrt(p(1)));end
    if k=="log";return collect(complex_log(p(1)));end
    if k=="poly";return fmap(complex_polynomial(pairs(a[4:end]),p(1)));end
    if k=="rational";e=3+2*Int(a[3]);return fmap(complex_rational(pairs(a[4:e]),pairs(a[e+2:end]),p(1)));end
    if k=="mobius";return fmap(mobius_map(pairs(a)...));end
    if k=="winding";return [winding_number(pairs(Int.(a[3:end])),Tuple(Int.(a[1:2])))];end
    if k=="cut";return [Int(contour_hits_cut(pairs(Int.(a))))];end
    if k=="contour"
        e=2+2*Int(a[2]);v=pairs(Int.(a[3:e]));t=a[e+2:end]
        ts=[((Int(t[i]),Int(t[i+1])),(t[i+2],t[i+3]),Int(t[i+4])) for i in 1:5:length(t)]
        r=laurent_contour_integral(v,ts,Int(a[1]))
        return [r.integral...,r.prediction...,r.minDistance,r.truncationBound,r.errorEstimate,r.evaluations,r.windings...]
    end
    error(k)
end
@testset "Independent complex and contour fixtures" begin
    for line in eachline(joinpath(@__DIR__,"analysis/complex-fixtures.txt"))
        k,raw,expected=split(line,"|");a=parse.(Float64,split(raw,","))
        if expected=="error";@test_throws ArgumentError evaluate(k,a);continue;end
        got=evaluate(k,a);want=parse.(Float64,split(expected,","))
        @test length(got)==length(want)
        @test all(near.(got,want))
    end
end
@testset "Principal branch and scaled arithmetic" begin
    @test complex_branch((-1.,-0.))=="cut"
    @test complex_branch((0.,0.))=="zero"
    @test complex_branch((-1.,1e-6))=="regular"
    @test near(complex_log((-1.,-0.))[2],pi)
    @test complex_log((-1.,-1e-6))[2]<0
    @test near(complex_sqrt((-4.,-0.))[2],2)
    @test complex_divide((1e100,1e-300),(1.,0.))[2]==1e-300
    tiny=nextfloat(0.)
    @test_throws ArgumentError complex_divide((tiny,tiny),(1.,1.))
    @test_throws ArgumentError complex_divide((1e100,0.),(10.,tiny))
    @test complex_divide((tiny,0.),(1.,0.))==(tiny,0.)
    @test complex_divide((tiny,tiny),(tiny,tiny))==(1.,0.)
    small=nextfloat(0.);r=sqrt(small);x,y=complex_sqrt((small,small))
    @test near(x/r,sqrt((sqrt(2)+1)/2))
    @test near(y/r,sqrt((sqrt(2)-1)/2))
    @test near(complex_log((small,small))[1],log(small)+log(sqrt(2)))
    z=(2.,-1.);q=complex_sqrt(z)
    @test all(near.(complex_multiply(q,q),z))
end
@testset "Möbius derivative and contour convergence" begin
    a,b,c,d,z=(1.,1.),(2.,0.),(1.,-1.),(3.,1.),(-2.,1.);h=1e-5
    r=mobius_map(a,b,c,d,z);u=mobius_map(a,b,c,d,(z[1]+h,z[2])).value;v=mobius_map(a,b,c,d,(z[1]-h,z[2])).value
    @test all(near.((u.-v)./(2*h),r.derivative,1e-8))
    e1=complex_multiply(r.derivative,(1,0));e2=complex_multiply(r.derivative,(0,1))
    @test near(sum(e1.*e2),0)
    @test near(hypot(e1...),hypot(e2...))
    sq=[(-2,-2),(2,-2),(2,2),(-2,2)];terms=[((0,0),(1,0),1)]
    r1=laurent_contour_integral(sq,terms,16);r2=laurent_contour_integral(sq,terms,32)
    e=abs(r2.integral[2]-r2.prediction[2])
    @test abs(r1.integral[2]-r1.prediction[2])/e>3.7
    @test near(r2.errorEstimate/e,1,.01)
    rev=laurent_contour_integral(reverse(sq),terms,32)
    @test near(rev.integral[2],-r2.integral[2])
    @test rev.windings==[-1]
    @test r2.minDistance==2
    @test e<=r2.truncationBound
    @test_throws ArgumentError winding_number(sq,(2,0))
    @test_throws ArgumentError winding_number([(0,0),(1000001,0)],(1,0))
    @test_throws ArgumentError contour_hits_cut([(0,0)])
    @test_throws ArgumentError laurent_contour_integral(sq,[((2,0),(0,0),1)],16)
    @test_throws ArgumentError laurent_contour_integral(sq,[((0,0),(0,0),0)],16)
    @test_throws ArgumentError laurent_contour_integral(sq,[],16)
    @test_throws ArgumentError complex_exp((701,0))
    @test_throws ArgumentError complex_polynomial([], (0,0))
    @test_throws ArgumentError complex_multiply((Inf,0),(0,0))
end
