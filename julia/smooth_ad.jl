module SmoothAD
export smooth_graph
const MAX=1e100;const MIN=1e-250
function scalar(x)
    x isa Real && !(x isa Bool) && -MAX<=x<=MAX || throw(ArgumentError("Unresolved numeric range"))
    v=Float64(x)
    isfinite(v) && (x==0 || v!=0 && abs(v)>=MIN) || throw(ArgumentError("Unresolved numeric range"))
    v==0 ? 0. : v
end
function idx(x,l,h)
    x isa Integer && !(x isa Bool) && l<=x<=h || throw(ArgumentError("Invalid graph integer"))
    Int(x)
end
listlike(x)=x isa AbstractVector || x isa Tuple
function vec(x,l,h)
    listlike(x)&&l<=length(x)<=h||throw(ArgumentError("Invalid vector shape"))
    Float64[scalar(t) for t in x]
end
function total(a)
    s=c=0.
    for v in a;t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t;end
    scalar(s+c)
end
function mul(a...)
    any(iszero,a)&&return 0.
    v=1.
    for x in a;v*=x;v==0&&throw(ArgumentError("Underflow"));v=scalar(v);end;v
end
function divide(a,b)
    b!=0||throw(ArgumentError("Division by zero"));x=a/b
    a!=0&&x==0&&throw(ArgumentError("Underflow"));scalar(x)
end
function power(a,n)
    n==0&&return 1.;a==0&&n<0&&throw(ArgumentError("Power singularity"))
    v=a^n;a!=0&&v==0&&throw(ArgumentError("Underflow"));scalar(v)
end
binary(op)=op in (2,3,4,6)
function graph(nodes,n)
    listlike(nodes)&&1<=length(nodes)<=128||throw(ArgumentError("Invalid graph size"))
    rows=Tuple{Int,Union{Float64,Int},Int}[]
    for (i,row) in enumerate(nodes)
        listlike(row)&&length(row)==3||throw(ArgumentError("Invalid node"))
        op,a,b=row;op=idx(op,0,12)
        if op==0;a=scalar(a);b=idx(b,0,0)
        elseif op==1;a=idx(a,0,n-1);b=idx(b,0,0)
        else;a=idx(a,0,i-2);b=binary(op) ? idx(b,0,i-2) : op==12 ? idx(b,-8,8) : idx(b,0,0)
        end
        push!(rows,(op,a,b))
    end;rows
end
function coefficients(op,a,b,k)
    op==2&&return (total((a,b)),1.,1.,0.,0.,0.)
    op==3&&return (total((a,-b)),1.,-1.,0.,0.,0.)
    op==4&&return (mul(a,b),b,a,0.,1.,0.)
    op==5&&return (-a,-1.,0.,0.,0.,0.)
    if op==6
        y=divide(a,b);p=divide(1,b);q=-divide(y,b);h=-divide(p,b);return (y,p,q,0.,h,-divide(mul(2,q),b))
    elseif op in (7,8)
        abs(a)<=2^20||throw(ArgumentError("Trig argument outside range"));s=scalar(sin(a));c=scalar(cos(a))
        return op==7 ? (s,c,0.,-s,0.,0.) : (c,-s,0.,-c,0.,0.)
    elseif op==9
        abs(a)<=230||throw(ArgumentError("Exp argument outside range"));e=scalar(exp(a));return (e,e,0.,e,0.,0.)
    elseif op==10
        a>0||throw(ArgumentError("Log domain"));p=divide(1,a);return (scalar(log(a)),p,0.,-mul(p,p),0.,0.)
    elseif op==11
        a>0||throw(ArgumentError("Sqrt derivative domain"));y=scalar(sqrt(a));p=divide(.5,y);return (y,p,0.,-divide(mul(.5,p),a),0.,0.)
    elseif op==12
        y=power(a,k);p=k==0 ? 0. : mul(k,power(a,k-1));h=k in (0,1) ? 0. : mul(k*(k-1),power(a,k-2))
        return (y,p,0.,h,0.,0.)
    end
    throw(ArgumentError("Invalid operator"))
end
function smooth_graph(nodes,inputs,outputs,direction,weights)
    x=vec(inputs,1,16);v=vec(direction,length(x),length(x));g=graph(nodes,length(x))
    listlike(outputs)&&1<=length(outputs)<=16||throw(ArgumentError("Invalid output list"))
    out=Int[idx(j,0,length(g)-1)+1 for j in outputs];w=vec(weights,length(out),length(out))
    values=Float64[];tangent=Float64[];second=Float64[];locals=NTuple{6,Float64}[]
    for (op,a,b) in g
        if op<2;push!(values,op==0 ? scalar(a) : x[Int(a)+1]);push!(tangent,op==0 ? 0. : v[Int(a)+1]);push!(second,0.);push!(locals,ntuple(_->0.,6));continue;end
        ai=Int(a)+1;j=binary(op) ? b+1 : ai;z=coefficients(op,values[ai],values[j],b);y,p,q,h,k,l=z;u,r=tangent[ai],tangent[j]
        push!(values,y);push!(tangent,total((mul(p,u),mul(q,r))))
        push!(second,total((mul(p,second[ai]),mul(q,second[j]),mul(h,u,u),mul(2,k,u,r),mul(l,r,r))));push!(locals,z)
    end
    pending=[Float64[] for _ in g];dpending=[Float64[] for _ in g];ip=[Float64[] for _ in x];dip=[Float64[] for _ in x]
    adjoints=zeros(length(g));tangentAdjoints=zeros(length(g))
    for (j,z) in zip(out,w);push!(pending[j],z);end
    for i=length(g):-1:1
        d=total(pending[i]);dd=total(dpending[i]);adjoints[i]=d;tangentAdjoints[i]=dd;op,a,b=g[i];op==0&&continue;ai=Int(a)+1
        if op==1;push!(ip[ai],d);push!(dip[ai],dd);continue;end
        _,p,q,h,k,l=locals[i];j=binary(op) ? b+1 : ai;u,r=tangent[ai],tangent[j]
        push!(pending[ai],mul(d,p));append!(dpending[ai],(mul(dd,p),mul(d,h,u),mul(d,k,r)))
        if binary(op);push!(pending[j],mul(d,q));append!(dpending[j],(mul(dd,q),mul(d,k,u),mul(d,l,r)));end
    end
    outputValues=values[out];jvp=tangent[out];directionalSecond=second[out]
    (;values,tangent,second,adjoints,tangentAdjoints,outputValues,jvp,directionalSecond,vjp=total.(ip),hvp=total.(dip),
      weightedValue=total(mul(y,z) for (y,z) in zip(outputValues,w)),weightedDirectionalSecond=total(mul(y,z) for (y,z) in zip(directionalSecond,w)))
end
end
