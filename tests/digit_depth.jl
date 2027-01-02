using Test
include("../julia/digits.jl")
using .Digits
const ROOT=joinpath(@__DIR__,"..")
ns(s)=parse.(Float64,split(s,','))
ints(s)=parse.(Int,split(s,','))
function unpack(d,v)
    out=NamedTuple[];j=1
    for (dim,n) in zip(d,d[2:end])
        w=Vector{Float64}[];b=Float64[]
        for _=1:n;push!(b,v[j]);push!(w,v[j+1:j+dim]);j+=1+dim;end
        push!(out,(weights=w,bias=b))
    end
    @test j==length(v)+1;out
end
flatten(m)=[v for l in m for (r,b) in zip(l.weights,l.bias) for v in [b;r]]
near(a,b,tiny=false)=@test abs(a-b)<=max(tiny ? 5e-323 : 2e-12,1e-10*abs(b))
function compare(a,b,tiny=false)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y,tiny);end
end
mlp=parse_digit_model(read(joinpath(ROOT,"data/digits/mlp.tsv"),String));linear=parse_digit_model(read(joinpath(ROOT,"data/digits/linear.tsv"),String))
@testset "portable digit oracle" begin
for i=1:4,line in eachline(joinpath(@__DIR__,"digit-depth-fixtures-$i.tsv"))
    startswith(line,"#")&&continue;a=split(line,'\t')
    if a[1]=="F"
        ov=a[4]=="-" ? nothing : (parse(Int,split(a[4],',')[1]),ns(a[4])[2])
        f=digit_forward(a[2]=="mlp" ? mlp : linear,ns(a[3]),ov)
        for (key,v) in zip((:preActivation,:activation,:usedActivation),a[5:7])
            compare(vcat([getproperty(l,key) for l in f.layers]...),ns(v))
        end
        compare(f.logits,ns(a[8]));compare(f.probabilities,ns(a[9]),true);compare(f.logProbabilities,ns(a[10]));@test f.prediction==parse(Int,a[11])
    else
        m=unpack(ints(a[2]),ns(a[3]));x=ns.(split(a[4],';'));y=ints(a[5]);g=digit_batch_gradient(m,x,y);loss=parse(Float64,a[7]);tiny=0<loss<1e-15
        compare(flatten(g.gradients),ns(a[6]),tiny);near(g.meanLoss,loss,tiny);@test g.correct==parse(Int,a[8]);@test g.kinks==parse(Int,a[9]);@test g.count==length(x)
    end
end
end
@testset "conditional finite differences and selected contribution" begin
    m=[(weights=[[.5,.25],[-.1,.4]],bias=[.25,-.7]),(weights=[[.3,-.4],[-.5,.1]],bias=[.2,.1])];x=[[.5,.75],[.125,1.]];y=[0,1];g=digit_batch_gradient(m,x,y);@test g.kinks==0
    loss(q)=digit_batch_gradient(q,x,y).meanLoss
    for l=1:length(m),i=1:length(m[l].weights),j=0:length(m[l].weights[i])
        p=digit_model(m);q=digit_model(m);eps=1e-5
        if j==0;p[l].bias[i]+=eps;q[l].bias[i]-=eps;v=g.gradients[l].bias[i]
        else;p[l].weights[i][j]+=eps;q[l].weights[i][j]-=eps;v=g.gradients[l].weights[i][j];end
        @test abs((loss(p)-loss(q))/(2*eps)-v)<2e-9
    end
    @test loss(digit_gradient_step(m,x,y,.02).model)<g.meanLoss
    x=[i%17/16 for i=0:63];a=digit_forward(mlp,x);b=digit_forward(mlp,x,(19,2.25));@test b.layers[1].usedActivation[20]==2.25;@test a.layers[1].activation==b.layers[1].activation;@test a.logits!=b.logits
    c=digit_contributions(mlp,x,1,0,(19,2.25));@test c.preActivation==b.logits[1];near(sum(c.products)+c.bias,c.preActivation)
    @test digit_forward([(weights=[[1.,2.0^-54,-1.],[0.,0.,0.]],bias=[0.,0.])],[1.,1.,1.]).logits[1]==2.0^-54
end
@testset "editor and strict guards" begin
    e=DigitEditor(mlp);x=model(e);x[1].weights[1][1]=20;@test model(e)==mlp
    @test edit!(e,UInt8(0),Int8(19),UInt8(63),2);@test edit!(e,1,9,nothing,-2);edited=model(e);@test reset_layer!(e,0);@test model(e)[1]==mlp[1];@test model(e)[2]!=mlp[2];@test undo!(e);@test model(e)==edited;@test redo!(e);@test reset_all!(e);@test model(e)==mlp;@test undo!(e);@test edit!(e,0,0,0,5);@test !can_redo(e);@test !edit!(e,0,0,0,5)
    cap=DigitEditor(mlp)
    for i=1:40;edit!(cap,0,0,0,isodd(i) ? 2 : 1);end
    n=0;while undo!(cap);n+=1;end;@test n==32
    @test normalize_digit_pixels(fill(UInt8(16),64))==ones(64)
    for bad in (true,typemin(Int),typemax(UInt),1.0)
        @test_throws ArgumentError edit!(e,bad,0,0,1)
        @test_throws ArgumentError digit_batch_gradient(mlp,[ones(64)],[bad])
    end
    @test_throws ArgumentError digit_model([])
    @test_throws ArgumentError digit_model([(weights=[[0],[0,1]],bias=[0,0])])
    @test_throws ArgumentError digit_model([(weights=[[NaN],[0]],bias=[0,0])])
    @test_throws ArgumentError digit_forward(mlp,ones(64),(20,0))
    @test_throws ArgumentError digit_forward(linear,ones(64),(0,1))
    @test_throws ArgumentError normalize_digit_pixels(fill(1.5,64))
    @test_throws ArgumentError edit!(e,0,0,0,21)
    @test_throws ArgumentError parse_digit_model("2\t2\n0.000000000000\tbad")
end
