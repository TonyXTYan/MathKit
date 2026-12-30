module ExactGraph
export exact_graph_forward, exact_graph_reverse, exact_graph_intervals, exact_graph_root_bracket, exact_graph_integral_bounds
const LIMIT = Int128(9007199254740991)
function narrow(x)
    x isa Integer && !(x isa Bool) && -LIMIT<=x<=LIMIT || throw(ArgumentError("expected safe integer"))
    Int(x)
end
seq(x)=(x isa AbstractVector || x isa Tuple) ? x : throw(ArgumentError("expected vector or tuple"))
function vec(x)
    1<=length(seq(x))<=16 || throw(ArgumentError("variable count"))
    [narrow(v) for v in x]
end
add(a,b)=narrow(Int128(a)+Int128(b))
sub(a,b)=narrow(Int128(a)-Int128(b))
mul(a,b)=narrow(Int128(a)*Int128(b))
neg(a)=narrow(-Int128(a))
function graph(nodes,n)
    1<=length(seq(nodes))<=128 || throw(ArgumentError("graph size"))
    out=NTuple{3,Int}[]
    for (i,row) in enumerate(nodes)
        length(seq(row))==3 || throw(ArgumentError("node shape"))
        op,a,b=[narrow(t) for t in row]
        if !(0<=op<=5) || (op==0 && b!=0) || (op==1 && (!(0<=a<n)||b!=0)) || (op>=2 && (!(0<=a<i-1)||(op==5 ? b!=0 : !(0<=b<i-1))))
            throw(ArgumentError("invalid opcode or forward reference"))
        end
        push!(out,(op, a,b))
    end
    out
end
primal(op,a,b)=op==2 ? add(a,b) : op==3 ? sub(a,b) : op==4 ? mul(a,b) : neg(a)
function values(g,x)
    v=Int[]
    for (op,a,b) in g
        push!(v,op==0 ? a : op==1 ? x[a+1] : primal(op,v[a+1],v[b+1]))
    end
    v
end
function exact_graph_forward(nodes,inputs)
    x=vec(inputs);g=graph(nodes,length(x));v=values(g,x);d=Vector{Int}[]
    for (op,a,b) in g
        row=Int[]
        for j in eachindex(x)
            push!(row,op==0 ? 0 : op==1 ? Int(a+1==j) : op==2 ? add(d[a+1][j],d[b+1][j]) : op==3 ? sub(d[a+1][j],d[b+1][j]) :
                op==4 ? add(mul(d[a+1][j],v[b+1]),mul(v[a+1],d[b+1][j])) : neg(d[a+1][j]))
        end
        push!(d,row)
    end
    (values=v,gradients=d,value=v[end],gradient=d[end])
end
function exact_graph_reverse(nodes,inputs)
    x=vec(inputs);g=graph(nodes,length(x));v=values(g,x);d=zeros(Int,length(g));d[end]=1;grad=zeros(Int,length(x))
    for i in reverse(eachindex(g))
        op,a,b=g[i];z=d[i];(z==0||op==0)&&continue
        a+=1;b+=1
        if op==1;grad[a]=add(grad[a],z)
        elseif op==2;d[a]=add(d[a],z);d[b]=add(d[b],z)
        elseif op==3;d[a]=add(d[a],z);d[b]=sub(d[b],z)
        elseif op==4;d[a]=add(d[a],mul(z,v[b]));d[b]=add(d[b],mul(z,v[a]))
        else;d[a]=sub(d[a],z)
        end
    end
    (values=v,adjoints=d,value=v[end],gradient=grad)
end
function box(x)
    1<=length(seq(x))<=16||throw(ArgumentError("box size"))
    out=Vector{Int}[]
    for p in x
        length(seq(p))==2||throw(ArgumentError("interval shape"))
        l,u=[narrow(t) for t in p];l<=u||throw(ArgumentError("reversed interval"))
        push!(out,[l,u])
    end
    out
end
function interval(op,a,b)
    l,u=a;v,w=b
    op==2&&return [add(l,v),add(u,w)]
    op==3&&return [sub(l,w),sub(u,v)]
    if op==4
        p=[mul(l,v),mul(l,w),mul(u,v),mul(u,w)];return [minimum(p),maximum(p)]
    end
    [neg(u),neg(l)]
end
function exact_graph_intervals(nodes,inputs)
    x=box(inputs);g=graph(nodes,length(x));out=Vector{Int}[]
    for (op,a,b) in g
        push!(out,op==0 ? [a,a] : op==1 ? copy(x[a+1]) : interval(op,out[a+1],out[b+1]))
    end
    (intervals=out,interval=out[end])
end
function exact_graph_root_bracket(g,l,u)
    l,u=narrow(l),narrow(u);l<=u||throw(ArgumentError("reversed interval"))
    a=exact_graph_intervals(g,[[l,l]]).interval[1];b=exact_graph_intervals(g,[[u,u]]).interval[1]
    L,U=exact_graph_intervals(g,[[l,u]]).interval
    (endpointValues=[a,b],bracket=a==0||b==0||a<0<b||b<0<a,excluded=L>0||U<0,interval=[L,U])
end
function exact_graph_integral_bounds(g,partition)
    2<=length(seq(partition))<=129||throw(ArgumentError("partition size"))
    p=[narrow(t) for t in partition];lo=0;hi=0
    for i in 2:length(p)
        p[i]>p[i-1]||throw(ArgumentError("partition must strictly increase"))
        w=sub(p[i],p[i-1]);l,u=exact_graph_intervals(g,[[p[i-1],p[i]]]).interval
        lo=add(lo,mul(w,l));hi=add(hi,mul(w,u))
    end
    [lo,hi]
end
end
