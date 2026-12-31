using Test
include("../julia/MorseHeight.jl")
using .MorseHeight
function near(x,s)
    y=parse(Float64,s);y==0 ? x==0 : abs(x-y)<=5e-12*abs(y)
end
@testset "Morse heights" begin
    for row in readlines(joinpath(@__DIR__,"fixtures/morse-height.tsv"))
        lhs,rhs=split(row,'\t');s,v...=split(lhs,',');R,r,a...=parse.(Int,v);q=s=="sphere" ? sphere_height(a) : torus_height(R,r,a)
        kind,total,diff,levels,pts=split(rhs,'|')
        @test q.kind==kind
        @test q.morse==(kind=="isolated")
        @test q.indexSignSum==(total=="-" ? nothing : parse(Int,total))
        @test get(q,:saddleSquaredDifference,"-")==diff
        @test q.levels==(levels=="-" ? [] : [split(x,',') for x in split(levels,';')])
        if kind=="isolated"
            p=split(pts,';');@test length(q.criticalPoints)==length(p)
            for(x,o) in zip(p,q.criticalPoints)
                id,idx,degree,su,sv,nums...=split(x,',')
                @test o.id==id
                @test o.index==parse(Int,idx)
                @test o.localDegree==parse(Int,degree)
                @test o.hessianSigns==parse.(Int,[su,sv])
                @test all(near(y,z) for (y,z) in zip([o.position;o.height;o.hessianDiagonal],nums))
            end
        elseif kind=="criticalCircles"
            for(x,o) in zip(split(pts,';'),q.criticalCircles)
                id,z,R,h,k,j=split(x,',')
                @test o.id==id
                @test o.center==[0,0,parse(Int,z)]
                @test (o.radius,o.height,o.transverseHessian,o.transverseIndex)==Tuple(parse.(Int,[R,h,k,j]))
            end
        else
            @test isempty(q.criticalPoints)&&isempty(q.criticalCircles)
        end
    end
    @test torus_height(5,3,[3,0,4]).morse
    for a in (nothing,[],(1,2,true),[1,2,10001],[1,2,0.5],(typemin(Int),1,0),(typemax(UInt),1,0))
        @test_throws ArgumentError sphere_height(a)
    end
    for (R,r) in ((1,1),(2,0),(3,3),(10001,1))
        @test_throws ArgumentError torus_height(R,r,[1,2,3])
    end
    @test torus_height(UInt16(5),Int8(3),(Int8(3),UInt8(0),Int16(4))).saddleSquaredDifference=="0"
end
