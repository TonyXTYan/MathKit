using Test
include("../julia/finite_category.jl")
using .FiniteCategoryBackend
li(s)=s=="E" ? [] : [x=="-" ? nothing : parse(Int,x) for x in split(s,",")]
rows(s)=s=="E" ? [] : li.(split(s,";"))
csv(a)=isempty(a) ? "E" : join([x===nothing ? "-" : string(x) for x in a],",")
enc(a)=isempty(a) ? "E" : join(csv.(a),";")
function readcat(s)
    n,a,i,c=split(s,"~");(objectCount=parse(Int,n),arrows=rows(a),identities=li(i),composition=rows(c))
end
function fm(s)
    o,a=split(s,"~");(objects=li(o),arrows=li(a))
end
function sig(r)
    r.valid||return "bad:"*r.witness.kind*":"*csv(r.witness.indices)
    r.witness===nothing||error("success witness")
    hasproperty(r,:isNaturalIsomorphism)&&return "ok:"*string(Int(r.isNaturalIsomorphism))*":"*(r.componentInverses===nothing ? "-" : csv(r.componentInverses))
    hasproperty(r,:composite)&&return "ok:"*string(r.composite)
    hasproperty(r,:mediators)&&return "ok:"*enc(r.mediators)
    "ok"
end
@testset "finite category" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/finite-category.txt"))
        a=split(line,"|");c=readcat(a[2])
        r=a[1]=="C" ? check_finite_category(c) :
          a[1]=="F" ? check_finite_functor(c,readcat(a[3]),fm(a[4])) :
          a[1]=="N" ? check_finite_naturality(c,readcat(a[3]),fm(a[4]),fm(a[5]),li(a[6])) :
          a[1]=="P" ? check_parallel_paths(c,parse(Int,a[3]),li(a[4]),li(a[5])) :
          check_finite_product_cone(c,li(a[3])...)
        @test sig(r)==a[end]
    end
    c=readcat("2~0,0;1,1;0,1~0,1~0,-,-;-,1,2;2,-,-");e=readcat("0~E~E~E");f=fm("E~E")
    @test sig(check_finite_category(e))=="ok"
    @test sig(check_finite_naturality(e,e,f,f,[]))=="ok:1:E"
    @test sig(check_parallel_paths(c,0,[],[0]))=="ok:0"
    maximum=(objectCount=1,arrows=fill([0,0],32),identities=[0],composition=[[mod(g+h,32) for h in 0:31] for g in 0:31])
    @test check_finite_category(maximum).valid
    for n in (UInt8(2),Int8(2),big(2));@test check_finite_category(merge(c,(objectCount=n,)))==check_finite_category(c);end
    for n in (true,typemin(Int64),typemax(UInt64),big(2)^100);@test_throws ArgumentError check_finite_category(merge(c,(objectCount=n,)));end
    @test_throws ArgumentError check_finite_category(merge(c,(identities=[0,3],)))
    @test_throws ArgumentError check_finite_functor(c,c,fm("0,2~0,1,2"))
    @test_throws ArgumentError check_parallel_paths(c,0,fill(0,65),[])
    @test_throws ArgumentError check_finite_product_cone(c,0,1,0,0,3)
end
