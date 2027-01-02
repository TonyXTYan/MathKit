module Digits
include("inference_softmax.jl")
using .InferenceSoftmax: dense_layer,stable_softmax,softmax_cross_entropy
export digit_model, parse_digit_model, normalize_digit_pixels, digit_forward, digit_contributions, digit_batch_gradient, digit_gradient_step, DigitEditor, model, baseline, can_undo, can_redo, edit!, reset_layer!, reset_all!, undo!, redo!
function realnum(x,lo,hi)
    x isa Real&&!(x isa Bool)&&lo<=x<=hi || throw(ArgumentError("numeric bound"))
    v=Float64(x);isfinite(v)&&lo<=v<=hi||throw(ArgumentError("numeric bound"));v
end
function count(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("integer bound"));Int(x)
end
function vector(v,n,lo,hi)
    (v isa AbstractVector||v isa Tuple)&&length(v)==n||throw(ArgumentError("vector shape"));Float64[realnum(x,lo,hi) for x in v]
end
function digit_model(m)
    (m isa AbstractVector||m isa Tuple)&&length(m) in (1,2)||throw(ArgumentError("one or two layers"))
    out=NamedTuple[];d=0
    for (i,l) in enumerate(m)
        hasproperty(l,:weights)&&hasproperty(l,:bias)||throw(ArgumentError("matrix shape"))
        w=l.weights;(w isa AbstractVector||w isa Tuple)&&!isempty(w)&&(w[1] isa AbstractVector||w[1] isa Tuple)||throw(ArgumentError("matrix shape"))
        last=i==length(m);n=count(length(w),last ? 2 : 1,last ? 10 : 20);i==1&&(d=count(length(w[1]),1,64))
        push!(out,(weights=[vector(r,d,-20,20) for r in w],bias=vector(l.bias,n,-20,20)));d=n
    end
    out
end
function parse_digit_model(text)
    text isa AbstractString&&ncodeunits(text)<=40000||throw(ArgumentError("model text size"))
    lines=split(rstrip(replace(text,"\r\n"=>"\n")),'\n');tok=split(lines[1],'\t');all(s->occursin(r"^[0-9]{1,2}$",s),tok)||throw(ArgumentError("dimensions"))
    dims=parse.(Int,tok);length(dims) in (2,3)||throw(ArgumentError("dimensions"));count(dims[1],1,64);count(dims[end],2,10);length(dims)==3&&count(dims[2],1,20)
    length(lines)==1+sum(dims[2:end])||throw(ArgumentError("row count"));row=2;out=NamedTuple[]
    for i=1:length(dims)-1
        w=Vector{Float64}[];b=Float64[]
        for _=1:dims[i+1]
            a=split(chomp(lines[row]),'\t');row+=1
            length(a)==dims[i]+1&&all(s->occursin(r"^-?[0-9]{1,2}\.[0-9]{12}$",s),a)||throw(ArgumentError("weight token"))
            v=parse.(Float64,a);push!(b,v[1]);push!(w,v[2:end])
        end
        push!(out,(weights=w,bias=b))
    end
    digit_model(out)
end
function normalize_digit_pixels(x)
    (x isa AbstractVector||x isa Tuple)&&length(x)==64||throw(ArgumentError("pixel shape"));Float64[count(v,0,16)/16 for v in x]
end
function block(w,b,x,act="linear")
    pre=Float64[];activation=Float64[]
    for r=1:16:length(w)
        i=r:min(r+15,length(w));a=dense_layer(w[i],b[i],x,act)
        append!(pre,a.preActivation);append!(activation,a.activation)
    end
    (input=copy(x),preActivation=pre,activation=activation,usedActivation=copy(activation))
end
trans(a)=[[r[j] for r in a] for j=1:length(a[1])]
function forward(m,x,override=nothing)
    x=vector(x,length(m[1].weights[1]),0,1);traces=NamedTuple[];a=x
    for (i,l) in enumerate(m)
        hidden=i<length(m);r=block(l.weights,l.bias,a,hidden ? "relu" : "linear")
        if hidden&&override!==nothing
            (override isa Tuple||override isa AbstractVector)&&length(override)==2||throw(ArgumentError("override [index,value]"))
            j=count(override[1],0,length(l.weights)-1)+1;r.usedActivation[j]=realnum(override[2],0,1300)
        end
        push!(traces,r);a=r.usedActivation
    end
    length(m)==1&&override!==nothing&&throw(ArgumentError("linear model has no hidden activation"))
    merge((input=x,layers=traces,logits=copy(a),override=override===nothing ? nothing : Tuple(override)),stable_softmax(a))
end
digit_forward(m,x,override=nothing)=forward(digit_model(m),x,override)
function digit_contributions(m,x,layer,row,override=nothing)
    m=digit_model(m);f=forward(m,x,override);i=count(layer,0,length(m)-1)+1;j=count(row,0,length(m[i].weights)-1)+1;r=f.layers[i]
    (products=m[i].weights[j].*r.input,bias=m[i].bias[j],preActivation=r.preActivation[j])
end
function mean_outer(ds,xs)
    d=trans(ds);x=trans(xs);n=length(ds);b=zeros(length(d));cols=[block(d,b,c).preActivation./n for c in x]
    (weights=trans(cols),bias=block(d,b,ones(n)).preActivation./n)
end
function digit_batch_gradient(m,features,labels)
    m=digit_model(m);(features isa AbstractVector||features isa Tuple)&&(labels isa AbstractVector||labels isa Tuple)&&length(features)==length(labels)||throw(ArgumentError("batch shape"))
    n=count(length(features),1,64);k=length(m[end].weights);ys=[count(y,0,k-1) for y in labels]
    fs=[forward(m,x) for x in features];last=[softmax_cross_entropy(f.logits,y) for (f,y) in zip(fs,ys)];dl=[s.gradient for s in last];grad=NamedTuple[mean_outer(dl,[f.layers[end].input for f in fs])];kinks=0
    if length(m)==2
        vt=trans(m[2].weights);b=zeros(length(vt));dh=Vector{Float64}[]
        for (d,f) in zip(dl,fs)
            z=f.layers[1].preActivation;kinks+=sum(v==0 for v in z)
            push!(dh,[a>0 ? v : 0. for (v,a) in zip(block(vt,b,d).preActivation,z)])
        end
        pushfirst!(grad,mean_outer(dh,[f.input for f in fs]))
    end
    (gradients=grad,meanLoss=InferenceSoftmax.ksum(s.loss for s in last)/n,correct=sum(s.prediction==y for (s,y) in zip(last,ys)),count=n,kinks=kinks)
end
function digit_gradient_step(m,features,labels,rate)
    rate=realnum(rate,nextfloat(0.),1);m=digit_model(m);before=digit_batch_gradient(m,features,labels)
    next=[(weights=[r.-rate.*g for (r,g) in zip(l.weights,d.weights)],bias=l.bias.-rate.*d.bias) for (l,d) in zip(m,before.gradients)]
    (model=digit_model(next),before=before)
end
mutable struct DigitEditor
    base::Vector{NamedTuple}
    current::Vector{NamedTuple}
    past::Vector{Vector{NamedTuple}}
    future::Vector{Vector{NamedTuple}}
    DigitEditor(m)=new(digit_model(m),digit_model(m),Vector{NamedTuple}[],Vector{NamedTuple}[])
end
model(e::DigitEditor)=digit_model(e.current)
baseline(e::DigitEditor)=digit_model(e.base)
can_undo(e::DigitEditor)=!isempty(e.past)
can_redo(e::DigitEditor)=!isempty(e.future)
function commit!(e,m)
    m=digit_model(m);m==e.current&&return false;push!(e.past,e.current);length(e.past)>32&&popfirst!(e.past);e.current=m;empty!(e.future);true
end
function edit!(e,layer,row,column,value)
    m=model(e);i=count(layer,0,length(m)-1)+1;j=count(row,0,length(m[i].weights)-1)+1;v=realnum(value,-20,20)
    if column===nothing;m[i].bias[j]=v;else;m[i].weights[j][count(column,0,length(m[i].weights[j])-1)+1]=v;end
    commit!(e,m)
end
function reset_layer!(e,layer)
    m=model(e);i=count(layer,0,length(m)-1)+1;m[i]=baseline(e)[i];commit!(e,m)
end
reset_all!(e)=commit!(e,baseline(e))
function undo!(e)
    can_undo(e)||return false;push!(e.future,e.current);e.current=pop!(e.past);true
end
function redo!(e)
    can_redo(e)||return false;push!(e.past,e.current);e.current=pop!(e.future);true
end
end
