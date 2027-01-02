using Test
include("../julia/inference_softmax.jl")
using .InferenceSoftmax
lines(p)=readlines(joinpath(@__DIR__,p))
vals(s)=[x=="-" ? nothing : parse(Float64,x) for x in split(s,',')]
mat(s)=vals.(split(s,':'))
flat(a)=reduce(vcat,a)
function close(a,b)
    if b===nothing
        @test a===nothing
    else
        @test isfinite(a)&&abs(a-b)<=2e-10*max(1,abs(b))
    end
end
function compare(a,b)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);close(x,y);end
end
@testset "independent inference and softmax fixtures" begin
    for l in lines("inference-softmax.tsv")
        k,a,w=split(l,'\t');args=split(a,';');e=split(w,';')
        if k in ("gauss","gaussfit")
            x=vals(args[1]);v=vals(args[2]);r=k=="gauss" ? gaussian_mean_likelihood(x,v...) : gaussian_mean_fit(x,v...)
            z=vals(w);rv=[r.count,r.estimate,r.logLikelihood,r.score,r.fisherInformation,r.standardError]
            k=="gaussfit"&&append!(rv,r.confidence95)
            for (i,(q,y)) in enumerate(zip(rv,z))
                if i==4&&k=="gaussfit"
                    b=8eps(Float64)*max(1,maximum(abs.(x)))*length(x)/(v[1]^2);@test abs(q)<=max(b,2e-10)
                else
                    close(q,y)
                end
            end
        elseif k in ("poisson","poissonfit")
            x=Int.(vals(args[1]));r=k=="poisson" ? poisson_mean_likelihood(x,vals(args[2])...) : poisson_mean_fit(x)
            compare([r.count,r.total,r.estimate,r.logLikelihood,r.score,r.fisherInformation,r.standardError],vals(e[1]));@test r.status==e[2]
        elseif k=="soft"
            r=softmax_cross_entropy(vals(args[1]),parse(Int,args[2]))
            compare(r.probabilities,vals(e[1]));compare(r.logProbabilities,vals(e[2]))
            compare([r.prediction,r.loss,r.maxLogit,r.logNormalizerOffset],vals(e[3]));compare(r.gradient,vals(e[4]))
        elseif k=="dense"
            r=dense_layer(mat(args[1]),vals(args[2]),vals(args[3]),args[4]);compare(r.preActivation,vals(e[1]));compare(r.activation,vals(e[2]))
        elseif k=="batch"
            W,B,X,Y,eta=mat(args[1]),vals(args[2]),mat(args[3]),Int.(vals(args[4])),parse(Float64,args[5])
            r=linear_softmax_step(W,B,X,Y,eta);q=r.before
            compare([q.meanLoss,q.accuracy,q.safeRate],vals(e[1]));compare(flat(q.weightGradient),flat(mat(e[2])));compare(q.biasGradient,vals(e[3]))
            compare(flat(r.weights),flat(mat(e[4])));compare(r.bias,vals(e[5]))
            @test linear_softmax_batch(r.weights,r.bias,X,Y).meanLoss<=q.meanLoss+1e-9
        else
            error(k)
        end
    end
    @test_throws ArgumentError gaussian_mean_likelihood([],0,1)
    @test_throws ArgumentError gaussian_mean_fit([1],0)
    @test_throws ArgumentError poisson_mean_fit([-1])
    @test_throws ArgumentError poisson_mean_fit([1.5])
    @test_throws ArgumentError poisson_mean_likelihood([1],1e-7)
    @test_throws ArgumentError stable_softmax([1,Inf])
    @test_throws ArgumentError softmax_cross_entropy([0,1],2)
    @test_throws ArgumentError dense_layer([[1,2],[1]],[0,0],[1,2])
    @test_throws ArgumentError linear_softmax_batch([[0],[0]],[0,0],[],[])
    @test_throws ArgumentError linear_softmax_step([[0],[0]],[0,0],[[1]],[0],1)
    r=softmax_cross_entropy([1e12,-1e12],1);@test r.loss==2e12&&r.probabilities[2]==0
    @test poisson_mean_fit([0,0]).standardError===nothing
end
@testset "deterministic synthetic digit train and held-out" begin
    X=Vector{Vector{Float64}}();H=Vector{Vector{Float64}}();Y=Int[];HY=Int[]
    for l in lines("synthetic-digits.tsv")
        sp,y,x=split(l,'\t')
        if sp=="train";push!(X,vals(x));push!(Y,parse(Int,y))
        else;push!(H,vals(x));push!(HY,parse(Int,y));end
    end
    @test isempty(intersect(Set(Tuple.(X)),Set(Tuple.(H))))
    meta,losses,refW,refB,pred,hpred=lines("synthetic-digits-reference.txt")
    steps,eta,acc,ha,loss,hl=vals(meta);W=[zeros(35) for _ in 1:10];B=zeros(10);prev=Inf;actual=Float64[]
    for i in 0:Int(steps)-1
        r=linear_softmax_step(W,B,X,Y,eta);q=r.before.meanLoss
        @test q<=prev+1e-12;prev=q
        i in (0,59,119,179)&&push!(actual,q)
        W,B=r.weights,r.bias
    end
    r=linear_softmax_batch(W,B,X,Y);h=linear_softmax_batch(W,B,H,HY);push!(actual,r.meanLoss)
    compare(actual,vals(losses));compare(flat(W),flat(mat(refW)));compare(B,vals(refB));compare([r.accuracy,h.accuracy,r.meanLoss,h.meanLoss],[acc,ha,loss,hl])
    predict(x)=stable_softmax(dense_layer(W,B,x).activation).prediction
    @test predict.(X)==vals(pred);@test predict.(H)==vals(hpred)
end

@testset "strict stored cancellation" begin
  rel(a,b)=@test a!=0 && abs(a/b-1)<3e-14
  for x in ([1e6,1e-12,-1e6],[1e6,-1e6,1e-12],[1e-12,1e6,-1e6],[1e-12,-1e6,1e6],[-1e6,1e6,1e-12],[-1e6,1e-12,1e6])
    r=gaussian_mean_likelihood(x,0,1e-6);rel(r.estimate,1e-12/3);rel(r.score,1.)
  end
  rel(gaussian_mean_likelihood([1e6,-1e6],1e-12,1e-6).score,-2.)
  rel(poisson_mean_likelihood([1,0,0],1/3).score,1.6653345369377348e-16)
  rel(dense_layer([[1000,1,-1000]],[0],[1e6,1e-8,1e6]).preActivation[1],1e-8)
  a=dense_layer([[1+2.0^-27,1],[0,0]],[0,0],[1-2.0^-27,-1]);@test a.preActivation[1]==-2.0^-54;@test stable_softmax(a.activation).prediction==1
  rel(dense_layer([[1,1]],[1],[1e-12,-1]).activation[1],1e-12)
  for x in ([1000.,1e-13,-1000.],[1e-13,-1000.,1000.],[-1000.,1000.,1e-13])
    r=linear_softmax_batch([[0],[0]],[0,0],[[v] for v in x],[0,0,0]);rel(r.weightGradient[1][1],-1.6666666666666667e-14);rel(r.weightGradient[2][1],1.6666666666666667e-14)
  end
  for (gap,ref) in ((40.,4.248354255291589e-18),(100.,3.720075976020836e-44),(700.,9.85967654375977e-305)), label in 0:1
    r=softmax_cross_entropy(label==0 ? [0.,-gap] : [-gap,0.],label);rel(r.loss,ref);rel(r.gradient[label+1],-ref);rel(r.gradient[2-label],ref)
  end
end
