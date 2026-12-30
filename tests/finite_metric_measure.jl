using Test
include("../julia/finite_metric_measure.jl")
using .FiniteMetricMeasure
@testset "Exact finite metric and measure reference" begin
    for line in eachline(joinpath(@__DIR__,"analysis/finite-metric-measure-fixtures.tsv"))
        op,astr,wstr=split(line,'\t');a=parse.(Int,split(astr,','));want=isempty(wstr) ? Int[] : parse.(Int,split(wstr,','));n=a[1];n2=op in ("contract","cauchy") ? n*n : 0
        if op=="metric"
            got=finite_metric_check(n,a[2:end])
        elseif op=="ball"
            got=finite_metric_ball(n,a[6:end],a[2],a[3],a[4],Bool(a[5]))
        elseif op=="contract"
            r=finite_metric_contraction(n,a[5:4+n2],a[5+n2:end],a[2],a[3],a[4]);got=[Int(r.valid),something(r.fixed,-1),length(r.witness),r.witness...,length(r.orbit),r.orbit...,r.distances...]
        elseif op=="cauchy"
            r=finite_metric_cauchy_tail(n,a[5:4+n2],a[5+n2:end],a[2],a[3]);got=[r.first,r.diameters...]
        elseif op=="measure"
            got=[finite_atomic_measure(a[2:1+n],a[2+n:end])]
        elseif op=="integral"
            r=finite_atomic_integral(a[3:2+n],a[3+n:2+2*n],a[3+2*n:end]);got=[r.mass,r.integral,r.l1,length(r.levels)]
            for l in r.levels
                append!(got,[l.value,l.mass,length(l.indices),l.indices...])
            end
        elseif op=="deviation"
            r=finite_atomic_deviation(a[4:3+n],a[4+n:3+2*n],a[4+2*n:end],a[2],a[3]);got=[r.badMass,r.l1,r.essentialMax,r.pointwiseMax,r.bad...]
        elseif op=="product"
            m=a[2];r=finite_atomic_product_integral(a[3:2+n],a[3+n:2+n+m],a[3+n+m:end]);got=[r.direct,r.rowTotal,r.colTotal,r.rows...,r.columns...]
        else
            got=[finite_observed_tail_below(a[2:end],n)]
        end
        @test got==want
    end
    d=[0,1,1,0]
    @test_throws ArgumentError finite_metric_check(0,Int[])
    @test_throws ArgumentError finite_metric_check(2,[0,1,1,NaN])
    @test_throws ArgumentError finite_metric_check(2,[0,-1,1,0])
    @test_throws ArgumentError finite_metric_check(2,[0,1,1,.5])
    @test_throws ArgumentError finite_metric_ball(2,[0,0,0,0],0,1,1,false)
    @test_throws ArgumentError finite_metric_ball(2,d,0,1,0,false)
    @test_throws ArgumentError finite_metric_ball(2,d,0,1,1,0)
    @test_throws ArgumentError finite_metric_contraction(2,d,[0,1],0,1,1)
    @test_throws ArgumentError finite_metric_contraction(2,d,[0,2],0,0,1)
    @test_throws ArgumentError finite_metric_cauchy_tail(2,d,Int[],1,1)
    @test_throws ArgumentError finite_atomic_measure([1,1],[0,0])
    @test_throws ArgumentError finite_atomic_integral([1],[1000001],[0])
    @test_throws ArgumentError finite_atomic_deviation([1],[0],[1],0,1)
    @test_throws ArgumentError finite_atomic_product_integral([1001],[1],[1])
    @test_throws ArgumentError finite_observed_tail_below([1],0)
    @test finite_metric_ball(2,d,0,1,1,false)==[0]
    @test finite_metric_ball(2,d,0,1,1,true)==[0,1]
    @test finite_atomic_deviation([0],[0],[1],1,1)==(badMass=0,l1=0,essentialMax=0,pointwiseMax=1,bad=[0])
    @test finite_observed_tail_below([2,1,2],2)==3
end

@testset "Validated integer representations" begin
    for T in (UInt,UInt8,Int8,Int16,BigInt)
        for (d,witness) in (([1,1,1,0],[1,0,0,-1]),([0,0,1,0],[2,0,1,-1]),
                             ([0,1,2,0],[3,0,1,-1]),([0,1,1,0],[0,-1,-1,-1]))
            got=finite_metric_check(T(2),T.(d))
            @test got==witness && eltype(got)==Int
        end
        d3=T.([0,1,4,1,0,1,4,1,0])
        @test finite_metric_check(T(3),d3)==[4,0,1,2]
        for n in (32,64)
            dist=T.([abs(i-j) for i in 0:n-1 for j in 0:n-1])
            @test finite_metric_check(T(n),dist)==[0,-1,-1,-1]
            ball=finite_metric_ball(T(n),dist,T(n-1),T(0),T(1),true)
            @test ball==[n-1] && eltype(ball)==Int
            r=finite_metric_contraction(T(n),dist,fill(T(0),n),T(n-1),T(0),T(1))
            @test r==(valid=true,witness=Int[],fixed=0,orbit=[n-1,0],distances=[n-1,0]) && eltype(r.orbit)==Int
            @test finite_metric_contraction(T(n),dist,T.(0:n-1),T(0),T(1),T(2)).witness==[0,1]
            @test finite_metric_cauchy_tail(T(n),dist,T.([n-1,0,0]),T(1),T(1))==(first=1,diameters=[n-1,0,0])
        end
        @test finite_atomic_deviation(T.([0,2]),T.([0,0]),T.([1,1]),T(1),T(1))==
          (badMass=2,l1=2,essentialMax=1,pointwiseMax=1,bad=[0,1])
        @test finite_observed_tail_below(T.([2,1,0]),T(2))==1
    end
    # Check original bounded domain before converting typemax/huge/negative values.
    d=[0,1,1,0]
    for bad in (typemax(UInt),big(2)^128,-big(2)^128,Int8(-1),UInt8(65),true)
        @test_throws ArgumentError finite_metric_check(bad,d)
    end
    for bad in (typemax(UInt),big(2)^128,-big(2)^128,Int8(-1),UInt8(2),true)
        @test_throws ArgumentError finite_metric_ball(2,d,bad,0,1,true)
        @test_throws ArgumentError finite_metric_contraction(2,d,[0,0],bad,0,1)
    end
    for bad in (typemax(UInt),big(2)^128,-big(2)^128,Int8(-1),true)
        @test_throws ArgumentError finite_metric_ball(2,d,0,bad,1,true)
        @test_throws ArgumentError finite_metric_contraction(2,d,[0,0],0,0,bad)
        @test_throws ArgumentError finite_observed_tail_below([1],bad)
    end
end
