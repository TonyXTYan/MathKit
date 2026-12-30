module FiniteMetricMeasure
export finite_metric_check,finite_metric_ball,finite_metric_contraction,finite_metric_cauchy_tail,finite_atomic_measure,finite_atomic_integral,finite_atomic_deviation,finite_observed_tail_below,finite_atomic_product_integral
const CAP=1_000_000
# Validate before conversion; narrow/unsigned caller types must not
# participate in index products or signed witness construction.
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("Integer outside finite reference domain"))
    Int(x)
end
function vec(x,n,lo,hi)
    x isa AbstractVector && length(x)==n || throw(ArgumentError("Invalid finite array shape"))
    [integer(v,lo,hi) for v in x]
end
metric(n,d)=vec(d,integer(n,1,64)^2,0,CAP)
function failure(n,d)
    for i in 0:n-1
        d[i*n+i+1]!=0 && return [1,i,i,-1]
    end
    for i in 0:n-1,j in i+1:n-1
        (d[i*n+j+1]==0||d[j*n+i+1]==0)&&return [2,i,j,-1]
        d[i*n+j+1]!=d[j*n+i+1]&&return [3,i,j,-1]
    end
    for i in 0:n-1,j in 0:n-1,k in 0:n-1
        d[i*n+k+1]>d[i*n+j+1]+d[j*n+k+1]&&return [4,i,j,k]
    end
    [0,-1,-1,-1]
end
function finite_metric_check(n,dist)
    n=integer(n,1,64);failure(n,metric(n,dist))
end
function checked_metric(n,dist)
    d=metric(n,dist)
    failure(n,d)[1]==0||throw(ArgumentError("Distance matrix violates metric axioms"))
    d
end
function ratio(num,den,positive=false)
    integer(num,positive ? 1 : 0,CAP),integer(den,1,CAP)
end
function finite_metric_ball(n,dist,center,num,den,closed)
    n=integer(n,1,64);d=checked_metric(n,dist);center=integer(center,0,n-1);num,den=ratio(num,den)
    closed isa Bool||throw(ArgumentError("Expected open/closed selection"))
    [j for j in 0:n-1 if closed ? den*d[center*n+j+1]<=num : den*d[center*n+j+1]<num]
end
function finite_metric_contraction(n,dist,mapping,start,num,den)
    n=integer(n,1,64);d=checked_metric(n,dist);f=vec(mapping,n,0,n-1);start=integer(start,0,n-1);num,den=ratio(num,den)
    num<den||throw(ArgumentError("Expected strict contraction"))
    for i in 0:n-1,j in 0:n-1
        den*d[f[i+1]*n+f[j+1]+1]>num*d[i*n+j+1]&&return (valid=false,witness=[i,j],fixed=nothing,orbit=Int[],distances=Int[])
    end
    orbit=[start];x=start
    for _ in 1:d[start*n+f[start+1]+1]+1
        nxt=f[x+1]
        nxt==x&&return (valid=true,witness=Int[],fixed=x,orbit=orbit,distances=[d[j*n+x+1] for j in orbit])
        push!(orbit,nxt);x=nxt
    end
    error("Internal contraction certificate failure")
end
function finite_metric_cauchy_tail(n,dist,sequence,num,den)
    n=integer(n,1,64);d=checked_metric(n,dist);num,den=ratio(num,den,true)
    sequence isa AbstractVector||throw(ArgumentError("Invalid sequence"))
    m=integer(length(sequence),1,128);p=vec(sequence,m,0,n-1);diameters=zeros(Int,m);first=m
    for i in m:-1:1
        v=i<m ? diameters[i+1] : 0
        for j in i+1:m
            v=max(v,d[p[i]*n+p[j]+1])
        end
        diameters[i]=v;den*v<num&&(first=i-1)
    end
    (first=first,diameters=diameters)
end
function weights(w,cap=CAP,maxn=64)
    w isa AbstractVector||throw(ArgumentError("Invalid atom weights"))
    vec(w,integer(length(w),1,maxn),0,cap)
end
function indices(s,n)
    s isa AbstractVector&&length(s)<=n||throw(ArgumentError("Invalid subset"))
    a=vec(s,length(s),0,n-1);length(unique(a))==length(a)||throw(ArgumentError("Repeated atom in subset"));a
end
function finite_atomic_measure(w,subset)
    a=weights(w);s=indices(subset,length(a));sum((a[j+1] for j in s),init=0)
end
function finite_atomic_integral(w,values,subset)
    a=weights(w);v=vec(values,length(a),-CAP,CAP);s=indices(subset,length(a))
    mass=integral=l1=0;levels=Dict{Int,Vector{Int}}()
    for j in s
        mass+=a[j+1];integral+=a[j+1]*v[j+1];l1+=a[j+1]*abs(v[j+1])
        push!(get!(levels,v[j+1],Int[]),j)
    end
    (mass=mass,integral=integral,l1=l1,levels=[(value=k,mass=sum(a[j+1] for j in s2),indices=sort(s2)) for (k,s2) in sort(collect(levels),by=first)])
end
function finite_atomic_deviation(w,reference,sample,num,den)
    a=weights(w);r=vec(reference,length(a),-CAP,CAP);v=vec(sample,length(a),-CAP,CAP);num,den=ratio(num,den,true)
    badMass=l1=essentialMax=pointwiseMax=0;bad=Int[]
    for j in eachindex(a)
        diff=abs(v[j]-r[j])
        if den*diff>=num
            badMass+=a[j];push!(bad,j-1)
        end
        l1+=a[j]*diff;pointwiseMax=max(pointwiseMax,diff);a[j]>0&&(essentialMax=max(essentialMax,diff))
    end
    (badMass=badMass,l1=l1,essentialMax=essentialMax,pointwiseMax=pointwiseMax,bad=bad)
end
function finite_observed_tail_below(values,threshold)
    values isa AbstractVector||throw(ArgumentError("Invalid observed sequence"))
    m=integer(length(values),1,128);v=vec(values,m,0,10^15);threshold=integer(threshold,1,10^15+1);first=m
    for i in m:-1:1
        v[i]>=threshold&&break;first=i-1
    end
    first
end
function finite_atomic_product_integral(row_weights,col_weights,values)
    a,b=weights(row_weights,1000,32),weights(col_weights,1000,32);n,m=length(a),length(b)
    v=vec(values,n*m,-CAP,CAP);rows=zeros(Int,n);columns=zeros(Int,m);direct=0
    for i in 1:n,j in 1:m
        x=v[(i-1)*m+j];direct+=a[i]*b[j]*x;rows[i]+=b[j]*x;columns[j]+=a[i]*x
    end
    (direct=direct,rowTotal=sum(a.*rows),colTotal=sum(b.*columns),rows=rows,columns=columns)
end
end
