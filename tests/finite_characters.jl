using Test
include("../julia/finite_characters.jl")
using .FiniteCharacters
v(s)=String.(split(s,","))
ints(s)=parse.(Int,v(s))
chunks(a,n)=[a[i:i+n-1] for i in 1:n:length(a)]
flat(a)=reduce(vcat,a)
function rep(s)
    d,z=split(s,":");n=parse(Int,d)
    chunks(chunks(chunks(ints(z),2),n),n)
end
function cert(x,f)
    d,c,cc,k,fa,no,ir=split(f,"/")
    @test x.dimension==parse(Int,d)
    @test flat(x.character)==ints(c)
    @test flat(x.classCharacter)==ints(cc)
    @test x.kernel==ints(k)
    @test x.faithful==(fa=="1")
    @test x.characterNorm==parse(Int,no)
    @test x.irreducible==(ir=="1")
    @test x.certificateValid
end
@testset "48 independent complex finite character cases" begin
for k in 1:4
    for line in eachline(joinpath(@__DIR__,"finite-characters-"*string(k)*".tsv"))
        f=split(line,"|");n=parse(Int,f[2]);e=parse(Int,f[3]);t=chunks(ints(f[4]),n);iv=ints(f[5])
        x=finite_character_decomposition(t,e,iv,rep.(split(f[6],";")),rep(f[7]))
        @test x.order==n
        @test x.conjugacyClasses==ints.(split(f[8],";"))
        for (r,s) in zip(x.representations,split(f[9],";"));cert(r,s);end
        cert(x.target,f[10])
        @test flat(flat(x.innerProducts))==v(f[11])
        @test x.orthonormal==(f[12]=="1")
        @test x.sumSquaredDimensions==parse(Int,f[13])
        @test x.complete==(f[14]=="1")
        @test flat(x.regularCharacter)==ints(f[15])
        @test x.certificateValid
        if f[16]=="-"
            @test x.regularMultiplicities===nothing
            @test x.targetMultiplicities===nothing
            @test x.regularReconstruction===nothing
            @test x.targetReconstruction===nothing
        else
            @test x.regularMultiplicities==ints(f[16])
            @test x.targetMultiplicities==ints(f[17])
            @test x.regularReconstruction==x.regularCharacter
            @test x.targetReconstruction==x.target.character
        end
    end
end
end
@testset "Typed exact guards" begin
t=[[0,1],[1,0]];iv=[0,1];r=[[[(Int8(1),UInt8(0))]], [[(Int8(-1),UInt8(0))]]]
@test finite_representation(t,UInt8(0),iv,r).faithful
@test_throws ArgumentError finite_representation([[0,1],[0,0]],0,iv,r)
for m in Any[[],[[[[1,0]]],[[[17,0]]]],[[[[1,0]]],[[[typemin(Int),0]]]],[[[(1,0)]],[[(typemax(UInt),0)]]],[[[(1,0)]],[[(true,0)]]],[[[[1,0]]],[[[0,1]]]]]
    @test_throws ArgumentError finite_representation(t,0,iv,m)
end
@test !finite_character_decomposition(t,0,iv,[r]).complete
end
