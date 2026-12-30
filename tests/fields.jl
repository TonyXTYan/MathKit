using Test
include("../julia/fields.jl")
using .Fields
function evaluate(k,a)
    j=1
    take(n)=begin r=a[j:j+n-1];j+=n;r end
    scalar()=only(take(1))
    poly(n)=[take(n+1) for _ in 1:scalar()]
    field(n)=[poly(n) for _ in 1:n]
    stokes(r)=[r.circulation,r.curlIntegral,r.circulationEdges...]
    if k=="jet"
        n=scalar();x=take(n);r=multivariable_polynomial_jet(poly(n),x);return [r.value,r.gradient...,vcat(r.hessian...)...]
    end
    if k=="direction"
        n=scalar();x=take(n);d=take(n);r=polynomial_directional(poly(n),x,d);return [r.derivative,r.tangent]
    end
    if k=="field"
        n=scalar();x=take(n);r=field_jet(field(n),x)
        return [r.value...,vcat(r.jacobian...)...,r.divergence,r.curl...,r.determinant]
    end
    if k=="integral"
        n=scalar();lo=take(n);hi=take(n);return [polynomial_box_integral(poly(n),lo,hi)]
    end
    if k=="rect"
        lo=take(2);hi=take(2);o=scalar();r=rectangle_theorems(field(2),lo,hi,o)
        return [stokes(r)...,r.flux,r.divergenceIntegral,r.fluxEdges...]
    end
    if k=="box"
        lo=take(3);hi=take(3);o=scalar();r=box_theorem(field(3),lo,hi,o);return [r.flux,r.divergenceIntegral,r.faceFlux...]
    end
    if k=="stokes"
        axis=scalar();z=scalar();lo=take(2);hi=take(2);o=scalar();return stokes(stokes_rectangle(field(3),axis,z,lo,hi,o))
    end
    error(k)
end
@testset "Independent exact field fixtures" begin
    for line in eachline(joinpath(@__DIR__,"analysis/fields-fixtures.txt"))
        k,raw,expected=split(line,"|");@test evaluate(k,parse.(Int,split(raw,",")))==split(expected,",")
    end
end
@testset "Jets, orientation and invalid domains" begin
    @test multivariable_polynomial_jet([[1,2,0],[-1,0,2]],[0,0])==(value="0",gradient=["0","0"],hessian=[["2","0"],["0","-2"]])
    @test polynomial_box_integral([[1,4,0]],[0,0],[1,1])=="1/5"
    rot=[[[-1,0,1]],[[1,1,0]]];r=rectangle_theorems(rot,[0,0],[2,3])
    @test r.circulation=="12"
    @test r.curlIntegral=="12"
    @test r.flux=="0"
    @test rectangle_theorems(rot,[0,0],[2,3],-1).circulation=="-12"
    f=[[],[[-1,0,0,1]],[[1,0,1,0]]]
    @test stokes_rectangle(f,0,2,[0,0],[2,3]).circulation=="12"
    @test stokes_rectangle(f,0,2,[0,0],[2,3],-1).curlIntegral=="-12"
    @test_throws ArgumentError multivariable_polynomial_jet([[1,1,4]],[0,0])
    @test_throws ArgumentError multivariable_polynomial_jet([[1,-1,0]],[0,0])
    @test_throws ArgumentError multivariable_polynomial_jet([[1001,0,0]],[0,0])
    @test_throws ArgumentError multivariable_polynomial_jet([[1,0,0]],[101,0])
    @test_throws ArgumentError multivariable_polynomial_jet(fill([1,0,0],65),[0,0])
    @test_throws ArgumentError field_jet([[]],[0,0])
    @test_throws ArgumentError polynomial_directional([],[0,0],[1,2,3])
    @test_throws ArgumentError rectangle_theorems(rot,[0,0],[0,2])
    @test_throws ArgumentError rectangle_theorems(rot,[0,0],[1,1],0)
    @test_throws ArgumentError stokes_rectangle(f,3,0,[0,0],[1,1])
    @test_throws ArgumentError stokes_rectangle(f,0,101,[0,0],[1,1])
end
