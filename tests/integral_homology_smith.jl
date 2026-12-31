using Test
include("../julia/integral_homology_smith.jl")
using .IntegralHomologySmith
vals(s)=s=="-" ? Int128[] : parse.(Int128,split(s,','))
mat(r,c,data)=(;rows=r,cols=c,data=Int128[x for x in data])
getm(a,i,j)=a.data[i*a.cols+j+1]
mm(a,b)=mat(a.rows,b.cols,[sum((getm(a,i,k)*getm(b,k,j) for k in 0:a.cols-1);init=Int128(0)) for i in 0:a.rows-1 for j in 0:b.cols-1])
eye(n)=mat(n,n,[i==j ? 1 : 0 for i in 0:n-1 for j in 0:n-1])
function verify(s,a)
    @test mm(mm(s.rowTransform,a),s.columnTransform)==s.diagonalMatrix
    @test mm(s.rowTransform,s.rowInverse)==eye(a.rows)
    @test mm(s.rowInverse,s.rowTransform)==eye(a.rows)
    @test mm(s.columnTransform,s.columnInverse)==eye(a.cols)
    @test mm(s.columnInverse,s.columnTransform)==eye(a.cols)
    x=copy(a.data);r,c=a.rows,a.cols
    for op in s.operations
        i,j,q=op.target,op.source,op.multiple
        if op.kind=="row-swap"
            for k in 0:c-1;x[i*c+k+1],x[j*c+k+1]=x[j*c+k+1],x[i*c+k+1];end
        elseif op.kind=="column-swap"
            for k in 0:r-1;x[k*c+i+1],x[k*c+j+1]=x[k*c+j+1],x[k*c+i+1];end
        elseif op.kind=="row-add"
            for k in 0:c-1;x[i*c+k+1]+=q*x[j*c+k+1];end
        elseif op.kind=="column-add"
            for k in 0:r-1;x[k*c+i+1]+=q*x[k*c+j+1];end
        elseif op.kind=="row-negate"
            for k in 0:c-1;x[i*c+k+1]=-x[i*c+k+1];end
        else
            error("bad operation")
        end
    end
    @test mat(r,c,x)==s.diagonalMatrix
end
@testset "Independent Smith and integral chain fixtures" begin
 for l in eachline(joinpath(@__DIR__,"fixtures/integral-homology-smith.tsv"))
    f=split(l,'|')
    if f[1]=="s"
        r,c=parse(Int,f[2]),parse(Int,f[3]);a=vals(f[4]);v=smith_normal_form(r,c,a);@test v.diagonal==vals(f[5]);verify(v,mat(r,c,a))
    elseif f[1]=="x"
        @test_throws ArgumentError smith_normal_form(parse(Int,f[2]),parse(Int,f[3]),vals(f[4]))
    else
        p,n,q=parse.(Int,f[2:4]);a,b=vals(f[5]),vals(f[6]);v=integral_chain_homology(p,n,q,a,b);lo,up=mat(p,n,a),mat(n,q,b)
        @test [v.rankLower,v.rankUpper,v.freeRank]==parse.(Int,f[7:9])
        @test v.torsion==vals(f[10]);verify(v.lowerSmith,lo);verify(v.quotientSmith,v.imageCoordinates)
        @test all(iszero,mm(lo,v.kernelBasis).data);@test all(iszero,mm(lo,v.quotientGenerators).data)
        for z in v.relations;@test mm(up,mat(q,1,z.witness)).data==z.generator.*z.order;end
    end
 end
 @test smith_normal_form(UInt8(2),Int8(2),Int8[2,0,0,3]).diagonal==[1,6]
 @test integral_chain_homology(0,1,1,[],[2]).torsion==[2]
 @test integral_chain_homology(0,3,0,[],[]).freeRank==3
 @test_throws ArgumentError smith_normal_form(typemax(UInt128),1,[])
 @test_throws ArgumentError smith_normal_form(1,1,[typemin(Int128)])
 @test_throws ArgumentError smith_normal_form(1,1,[true])
 @test_throws ArgumentError smith_normal_form(2,2,[1])
 @test_throws ArgumentError integral_chain_homology(1,1,1,[1],[1])
end
