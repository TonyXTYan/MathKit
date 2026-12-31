using Test
include("../julia/propositional_proof.jl")
using .PropositionalProofBackend
const FT=Dict("F"=>"false","C"=>"and","D"=>"or","I"=>"imp")
const PT=Dict("II"=>"impI","IE"=>"impE","AI"=>"andI","AL"=>"andL","AR"=>"andR","OL"=>"orL","OR"=>"orR","OE"=>"orE","FE"=>"falseE")
function parseast(s,mode)
    a=split(s,",");i=1
    function token()
        t=a[i];i+=1;t
    end
    function f()
        t=token();startswith(t,"A")&&return Any["atom",parse(Int,t[2:end])]
        t=="F"&&return Any["false"];Any[FT[t],f(),f()]
    end
    function p()
        t=token();startswith(t,"H")&&return Any["assume",parse(Int,t[2:end])]
        t in ("II","OR","FE")&&return Any[PT[t],f(),p()]
        t=="OL"&&return Any[PT[t],p(),f()]
        t in ("AL","AR")&&return Any[PT[t],p()]
        t=="OE"&&return Any[PT[t],p(),p(),p()]
        Any[PT[t],p(),p()]
    end
    r=mode=="f" ? f() : p();i==length(a)+1||error("fixture shape");r
end
ctx(s)=s=="E" ? [] : [parseast(x,"f") for x in split(s,";")]
function fc(f)
    f===nothing&&return "-";f[1]=="atom"&&return "A"*string(f[2]);f[1]=="false"&&return "F"
    (f[1]=="and" ? "C" : f[1]=="or" ? "D" : "I")*","*fc(f[2])*","*fc(f[3])
end
pathstr(p)=isempty(p) ? "E" : join(p,".")
function sig(r)
    r.valid&&return "ok";w=r.witness;"bad:"*w.kind*":"*pathstr(w.path)*":"*fc(w.expected)*":"*fc(w.actual)
end
stepstr(r)=isempty(r.steps) ? "E" : join([pathstr(s.path)*"/"*s.rule*"/"*string(s.contextDepth)*"/"*fc(s.formula) for s in r.steps],";")
@testset "constructive proof" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/propositional-proof.txt"))
        a=split(line,"|");h=ctx(a[2]);g=parseast(a[3],"f")
        if a[1]=="P"
            r=check_propositional_proof(h,g,parseast(a[4],"p"));@test sig(r)==a[5];@test stepstr(r)==a[6];@test (r.lean===nothing ? "-" : r.lean)==a[7]
        else
            r=propositional_counterexample(h,g);mask=r.counterexample===nothing ? "-" : string(sum(b ? 1<<(i-1) : 0 for (i,b) in enumerate(r.counterexample)))
            @test mask==a[4];@test r.testedAssignments==parse(Int,a[5]);@test r.classicallyValid==(mask=="-")
        end
    end
    p=Any["atom",0];excluded=Any["or",p,Any["imp",p,Any["false"]]]
    @test propositional_counterexample([],excluded).classicallyValid
    @test !check_propositional_proof([],excluded,["assume",0]).valid
    for n in (UInt8(0),Int8(0),big(0));@test check_propositional_proof([p],p,["assume",n]).valid;end
    for n in (true,typemax(UInt64),typemin(Int64),big(2)^100);@test_throws ArgumentError check_propositional_proof([p],p,["assume",n]);end
    @test_throws ArgumentError check_propositional_proof([],p,["eval","bad"])
    @test_throws ArgumentError check_propositional_proof([],["atom","sorry"],["assume",0])
    @test_throws ArgumentError check_propositional_proof([],["atom",8],["assume",0])
    f=p;for _ in 1:34;f=Any["imp",p,f];end
    @test_throws ArgumentError propositional_counterexample([],f)
end
