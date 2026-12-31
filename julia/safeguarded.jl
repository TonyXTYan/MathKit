module Safeguarded
export root_bracket,barycentric_interpolate,piecewise_linear,adaptive_simpson
const MAX=1e100;const NORMAL=floatmin(Float64)
function bounded(x,l=-MAX,h=MAX)
    x isa Real && !(x isa Bool) && l<=x<=h && isfinite(Float64(x)) || throw(ArgumentError("Bounded finite real required"))
    v=Float64(x); x!=0&&v==0&&throw(ArgumentError("Underresolved real"));iszero(v) ? 0. : v
end
function count(x,l,h)
    x isa Integer && !(x isa Bool) && l<=x<=h || throw(ArgumentError("Bounded integer required"))
    Int(x)
end
function total(xs)
    s=c=0.
    for x in xs;t=s+x;c+=abs(s)>=abs(x) ? (s-t)+x : (x-t)+s;s=t;end
    s+c
end
midpoint(a,b)=a+(b-a)/2
opposite(a,b)=a<0<b||b<0<a
valid(x)=x isa Real&&!(x isa Bool)&&-MAX<=x<=MAX&&isfinite(Float64(x))&&(x==0||Float64(x)!=0)
function root_bracket(f,lo,hi,method="bisection",derivative=nothing,x_tolerance=1e-10,relative_tolerance=0,max_iterations=128)
    applicable(f,0.)&&method in ("bisection","newton","secant")&&(method!="newton"||applicable(derivative,0.))||throw(ArgumentError("Invalid root callback/method"))
    a,b=bounded(lo),bounded(hi);a<b||throw(ArgumentError("Expected ordered distinct endpoints"))
    at,rt=bounded(x_tolerance,0,MAX),bounded(relative_tolerance,0,1);max_iterations=count(max_iterations,1,256)
    evaluations=de=0;fa=fb=nothing;trace=NamedTuple[]
    function evaluate(x)
        evaluations+=1;y=f(x);valid(y) ? Float64(y) : nothing
    end
    function finish(status)
        i=!isnothing(fa)&&(isnothing(fb)||abs(fa)<=abs(fb));est=i ? a : isnothing(fb) ? nothing : b;value=i ? fa : fb;m=midpoint(a,b)
        (status=status,lo=a,hi=b,fLo=fa,fHi=fb,estimate=est,residual=isnothing(value) ? nothing : abs(value),midpoint=m,radius=max(m-a,b-m),
         signBracket=!isnothing(fa)&&!isnothing(fb)&&(fa==0||fb==0||opposite(fa,fb)),evaluations=evaluations,derivativeEvaluations=de,trace=trace)
    end
    fa,fb=evaluate(a),evaluate(b)
    (isnothing(fa)||isnothing(fb))&&return finish("invalidEvaluation")
    if fa==0;b=a;fb=fa;return finish("sampledZero");end
    if fb==0;a=b;fa=fb;return finish("sampledZero");end
    opposite(fa,fb)||return finish("noSignChange")
    for _ in 1:max_iterations
        width=b-a;width<=at+rt*max(abs(a),abs(b))&&return finish("widthReached")
        m=midpoint(a,b);a<m<b||return finish("stagnated");x=m;used="bisection";candidate=NaN
        if method=="newton"
            p,y=abs(fa)<=abs(fb) ? (a,fa) : (b,fb);de+=1;d=derivative(p)
            if valid(d)&&d!=0;candidate=p-y/Float64(d);end
        elseif method=="secant";aa,bb=abs(fa),abs(fb);candidate=a+width*(aa/(aa+bb));end
        if a<candidate<b&&candidate-a>=width/4&&b-candidate>=width/4;x=candidate;used=method;end
        y=evaluate(x);push!(trace,(lo=a,hi=b,fLo=fa,fHi=fb,x=x,fx=y,used=used))
        isnothing(y)&&return finish("invalidEvaluation")
        if y==0;a=b=x;fa=fb=y;return finish("sampledZero");end
        if opposite(fa,y);b,fb=x,y;else;a,fa=x,y;end
    end
    finish(b-a<=at+rt*max(abs(a),abs(b)) ? "widthReached" : "iterationLimit")
end
function samples(x,y,l,h)
    (x isa AbstractVector||x isa Tuple)&&(y isa AbstractVector||y isa Tuple)&&length(x)==length(y)&&l<=length(x)<=h||throw(ArgumentError("Invalid interpolation samples"))
    rows=sort([(bounded(a),bounded(b)) for (a,b) in zip(x,y)],by=first)
    all(rows[i][1]>rows[i-1][1] for i in 2:length(rows))||throw(ArgumentError("Duplicate interpolation node"));rows
end
point(rows,t)=bounded(t,rows[1][1],rows[end][1])
function product(a,b)
    v=a*b;a!=0&&b!=0&&(!isfinite(v)||abs(v)<NORMAL)&&throw(ArgumentError("Underresolved product"));v
end
function ratio(a,b)
    v=a/b;a!=0&&abs(v)<NORMAL&&throw(ArgumentError("Underresolved ratio"));v
end
function barycentric_interpolate(x,y,t)
    rows=samples(x,y,1,32);t=point(rows,t)
    for (i,(u,v)) in enumerate(rows);u==t&&return (value=v,condition=1.,numeratorCondition=1.,nodeIndex=i-1);end
    if length(rows)==2;r=linear_pair(rows[1],rows[2],t);return (value=r.value,condition=1.,numeratorCondition=r.numeratorCondition,nodeIndex=nothing);end
    span=rows[end][1]-rows[1][1];weights=Float64[]
    for (i,(u,_)) in enumerate(rows)
        factors=Float64[];sign=1.
        for (j,(v,_)) in enumerate(rows)
            if i!=j;d=(u-v)/span;abs(d)>=1e-8||throw(ArgumentError("Unresolved relative node separation"));sign*=d>0 ? 1. : -1.;push!(factors,abs(d));end
        end
        push!(weights,sign/prod(sort!(factors)))
    end
    scale=maximum(abs,weights);delta=[t-u for (u,_) in rows];nearest=minimum(abs,delta)
    terms=[product(ratio(w,scale),ratio(nearest,d)) for (w,d) in zip(weights,delta)]
    den=total(terms);condition=total(abs.(terms))/abs(den)
    isfinite(condition)&&condition<=1e8||throw(ArgumentError("Unresolved barycentric conditioning"))
    weighted=[product(w,r[2]) for (w,r) in zip(terms,rows)];num=total(weighted);mass=total(abs.(weighted));nc=mass==0 ? 1. : mass/abs(num)
    isfinite(nc)&&nc<=1e8||throw(ArgumentError("Unresolved barycentric numerator cancellation"));value=num/den
    isfinite(value)&&(num==0||abs(value)>=NORMAL)||throw(ArgumentError("Unresolved interpolated value"))
    (value=value,condition=condition,numeratorCondition=nc,nodeIndex=nothing)
end
function two_sum(a,b)
    s=a+b;z=s-a;(s,(a-(s-z))+(b-z))
end
function two_product(a,b)
    (a==0||b==0)&&return (0.,0.);p=a*b
    isfinite(p)&&abs(p)>=2.0^-900||throw(ArgumentError("Unresolved exact product expansion"))
    (p,fma(a,b,-p))
end
function grow(expansion,v)
    q=v;nxt=Float64[]
    for e in expansion;s,r=two_sum(q,e);r!=0&&push!(nxt,r);q=s;end
    q!=0&&push!(nxt,q);nxt
end
function exact_linear(a,b,fa,fb,t)
    span=b-a;scale=ldexp(1.,floor(Int,log2(span)));expansion=Float64[]
    for (u,v,y) in ((b,t,fa),(t,a,fb)),d in two_sum(u,-v),z in two_product(ratio(d,scale),y)
        expansion=grow(expansion,z)
    end
    num=total(expansion);value=num/(span/scale);isfinite(value)&&(num==0||abs(value)>=NORMAL)||throw(ArgumentError("Unresolved interpolated value"));value
end
function linear_pair(left,right,t)
    a,fa=left;b,fb=right;w,v=ratio(b-t,b-a),ratio(t-a,b-a);p,q=product(w,fa),product(v,fb);num=total((p,q));mass=abs(p)+abs(q)
    c=mass==0 ? 1. : mass/abs(num);value=c>1e4 ? exact_linear(a,b,fa,fb,t) : num
    recovered=mass==0 ? 1. : mass/abs(value)
    (value=value,weights=[w,v],numeratorCondition=isfinite(recovered) ? recovered : nothing)
end
function piecewise_linear(x,y,t)
    rows=samples(x,y,2,512);t=point(rows,t)
    for (i,(u,v)) in enumerate(rows);u==t&&return (value=v,nodeIndex=i-1,segment=nothing,weights=nothing,numeratorCondition=1.);end
    j=findfirst(r->r[1]>t,rows);r=linear_pair(rows[j-1],rows[j],t)
    (;r...,nodeIndex=nothing,segment=[j-2,j-1])
end
function grid(a,b)
    m=midpoint(a,b);w=b-a
    a<m<b&&abs((m-a)/w-.5)<=5e-9&&abs((b-m)/w-.5)<=5e-9 ? m : nothing
end
function panel(a,b,fa,fm,fb)
    s=total((fa,4*fm,fb));avg=s/6;s!=0&&abs(avg)<NORMAL&&return nothing
    v=(b-a)*avg;avg!=0&&(!isfinite(v)||abs(v)<NORMAL) ? nothing : v
end
function adaptive_simpson(f,lo,hi,absolute_tolerance=1e-8,max_evaluations=8193,max_depth=20,min_depth=0)
    applicable(f,0.)||throw(ArgumentError("Expected native callable"))
    a,b=bounded(lo),bounded(hi);tol=bounded(absolute_tolerance,1e-250,1e200);max_evaluations=count(max_evaluations,3,8193);max_depth=count(max_depth,0,24);min_depth=count(min_depth,0,max_depth)
    sign=1.;if a>b;a,b=b,a;sign=-1.;end
    evaluations=deepest=0;accepted=Float64[];errors=Float64[];trace=NamedTuple[];stack=NamedTuple[]
    function evaluate(x)
        evaluations+=1;y=f(x);valid(y) ? Float64(y) : nothing
    end
    function finish(status,known=true,extra=Float64[])
        (status=status,value=known ? sign*total(vcat(accepted,extra,[z.s for z in stack])) : nothing,
         estimatedError=status=="estimatedConverged" ? total(errors) : nothing,evaluations=evaluations,acceptedPanels=length(accepted),
         unresolvedPanels=length(extra)+length(stack),maxDepthReached=deepest,trace=trace)
    end
    a==b&&return finish("estimatedConverged")
    m=grid(a,b);isnothing(m)&&return finish("stagnated",false)
    fa,fm,fb=evaluate(a),evaluate(m),evaluate(b);any(isnothing,(fa,fm,fb))&&return finish("invalidEvaluation",false)
    s=panel(a,b,fa,fm,fb);isnothing(s)&&return finish("numericFailure",false)
    push!(stack,(;a,b,m,fa,fm,fb,s,depth=0,tol))
    while !isempty(stack)
        z=pop!(stack);deepest=max(deepest,z.depth);l,r=grid(z.a,z.m),grid(z.m,z.b)
        (isnothing(l)||isnothing(r))&&return finish("stagnated",true,[z.s])
        evaluations+2<=max_evaluations||return finish("evaluationLimit",true,[z.s])
        fl,fr=evaluate(l),evaluate(r);(isnothing(fl)||isnothing(fr))&&return finish("invalidEvaluation",false,[z.s])
        sl,sr=panel(z.a,z.m,z.fa,fl,z.fm),panel(z.m,z.b,z.fm,fr,z.fb)
        (isnothing(sl)||isnothing(sr))&&return finish("numericFailure",false,[z.s])
        refined=total((sl,sr));delta=total((sl,sr,-z.s));err=abs(delta/15);corrected=total((refined,delta/15))
        if z.depth>=min_depth&&err<=z.tol;push!(accepted,corrected);push!(errors,err);push!(trace,(lo=z.a,hi=z.b,depth=z.depth,estimatedError=err,value=corrected));continue;end
        z.depth>=max_depth&&return finish("depthLimit",true,[refined])
        nxt=z.tol/2;nxt==0&&return finish("numericFailure",true,[refined])
        push!(stack,(a=z.m,b=z.b,m=r,fa=z.fm,fm=fr,fb=z.fb,s=sr,depth=z.depth+1,tol=nxt))
        push!(stack,(a=z.a,b=z.m,m=l,fa=z.fa,fm=fl,fb=z.fm,s=sl,depth=z.depth+1,tol=nxt))
    end;finish("estimatedConverged")
end
end
