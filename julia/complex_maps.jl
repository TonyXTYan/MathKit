"""Checked complex maps and exact bounded integer polygon geometry."""
module ComplexMaps
export complex_add,complex_multiply,complex_divide,complex_branch,complex_log,complex_sqrt,complex_exp,
    complex_polynomial,complex_rational,mobius_map,winding_number,contour_hits_cut,laurent_contour_integral
const LIMIT=1e100
const GEO=10^6
function point(z)
    (z isa Tuple||z isa AbstractVector)&&length(z)==2&&
      all(x->x isa Real&&!(x isa Bool)&&-LIMIT<=x<=LIMIT&&isfinite(Float64(x)),z)||
      throw(ArgumentError("Expected bounded finite complex coordinates"))
    (Float64(z[1]),Float64(z[2]))
end
function checked(x,y)
    isfinite(x)&&isfinite(y)||throw(ArgumentError("Non-finite complex arithmetic"))
    (x,y)
end
add(a,b)=checked(a[1]+b[1],a[2]+b[2])
sub(a,b)=checked(a[1]-b[1],a[2]-b[2])
mul(a,b)=checked(a[1]*b[1]-a[2]*b[2],a[1]*b[2]+a[2]*b[1])
scale(a,s)=checked(a[1]*s,a[2]*s)
function resolved(x,r)
    x!=0&&abs(r)<floatmin(Float64)&&throw(ArgumentError("Unresolved subnormal complex division"))
    r
end
div_product(x,y)=x!=0&&y!=0 ? resolved(x,x*y) : x*y
function divide(a,b)
    s=max(abs(b[1]),abs(b[2]));s!=0||throw(ArgumentError("Complex division by zero"))
    b[2]==0&&return checked(a[1]/b[1],a[2]/b[1])
    b[1]==0&&return checked(a[2]/b[2],-a[1]/b[2])
    u,v=resolved(b[1],b[1]/s),resolved(b[2],b[2]/s);n=u*u+v*v;ar,ai=a[1]/s,a[2]/s
    if isfinite(ar)&&isfinite(ai)
        resolved(a[1],ar);resolved(a[2],ai)
        return checked(div_product(ar,u/n)+div_product(ai,v/n),div_product(ai,u/n)-div_product(ar,v/n))
    end
    t=max(abs(a[1]),abs(a[2]));t==0&&return (0.,0.)
    x,y=resolved(a[1],a[1]/t),resolved(a[2],a[2]/t);ratio=t/s
    re,im=(div_product(x,u)+div_product(y,v))/n,(div_product(y,u)-div_product(x,v))/n
    isfinite(ratio) ? checked(re*ratio,im*ratio) : checked(div_product(re,t)/s,div_product(im,t)/s)
end
complex_add(a,b)=add(point(a),point(b))
complex_multiply(a,b)=mul(point(a),point(b))
complex_divide(a,b)=divide(point(a),point(b))
function complex_branch(z)
    x,y=point(z);x==y==0 ? "zero" : x<0&&y==0 ? "cut" : "regular"
end
function complex_log(z)
    x,y=point(z);m=max(abs(x),abs(y));m!=0||throw(ArgumentError("Logarithm undefined at zero"))
    (log(m)+log(hypot(x/m,y/m)),x<0&&y==0 ? Float64(pi) : atan(y,x))
end
function complex_sqrt(z)
    x,y=point(z);m=max(abs(x),abs(y));m==0&&return (0.,0.)
    r=hypot(x/m,y/m)
    if x>=0
        t=sqrt(m)*sqrt((r+x/m)/2);return checked(t,y/(2*t))
    end
    t=sqrt(m)*sqrt((r-x/m)/2);checked(abs(y)/(2*t),y<0 ? -t : t)
end
function complex_exp(z)
    x,y=point(z);abs(x)<=700&&abs(y)<=1e6||throw(ArgumentError("Expected bounded exponent"))
    r=exp(x);checked(r*cos(y),r*sin(y))
end
function poly(a,z)
    a isa AbstractVector&&1<=length(a)<=33||throw(ArgumentError("Expected 1–33 coefficients"))
    a=point.(a);v=a[end];d=(0.,0.)
    for p in Iterators.reverse(a[1:end-1]);d=add(mul(d,z),v);v=add(mul(v,z),p);end
    (value=v,derivative=d)
end
complex_polynomial(a,z)=poly(a,point(z))
function complex_rational(a,b,z)
    z=point(z);p=poly(a,z);q=poly(b,z);v=divide(p.value,q.value)
    (value=v,derivative=divide(sub(p.derivative,mul(v,q.derivative)),q.value))
end
function mobius_map(a,b,c,d,z)
    a,b,c,d,z=point.((a,b,c,d,z));det=sub(mul(a,d),mul(b,c))
    det!=(0.,0.)||throw(ArgumentError("Degenerate Möbius map"))
    den=add(mul(c,z),d)
    (value=divide(add(mul(a,z),b),den),derivative=divide(divide(det,den),den))
end
function integer_point(p)
    (p isa Tuple||p isa AbstractVector)&&length(p)==2&&
      all(x->x isa Integer&&!(x isa Bool)&&-GEO<=x<=GEO,p)||
      throw(ArgumentError("Expected integer geometry coordinates in [-1e6,1e6]"))
    (Int(p[1]),Int(p[2]))
end
function polygon(v)
    v isa AbstractVector&&2<=length(v)<=256||throw(ArgumentError("Expected 2–256 vertices"))
    integer_point.(v)
end
edges(v)=zip(v,vcat(v[2:end],v[1:1]))
cross(a,b,p)=(b[1]-a[1])*(p[2]-a[2])-(b[2]-a[2])*(p[1]-a[1])
on(a,b,p)=cross(a,b,p)==0&&all(j->min(a[j],b[j])<=p[j]<=max(a[j],b[j]),1:2)
function distance(a,b,p)
    dx,dy,px,py=b[1]-a[1],b[2]-a[2],p[1]-a[1],p[2]-a[2]
    l=dx*dx+dy*dy;q=px*dx+py*dy
    (l==0||q<=0)&&return hypot(px,py)
    q>=l&&return hypot(p[1]-b[1],p[2]-b[2])
    abs(cross(a,b,p))/sqrt(l)
end
function winding(v,p)
    n=0;d=Inf
    for (a,b) in edges(v)
        s=cross(a,b,p);on(a,b,p)&&throw(ArgumentError("Pole lies on contour"))
        if a[2]<=p[2]<b[2]&&s>0;n+=1;elseif b[2]<=p[2]<a[2]&&s<0;n-=1;end
        d=min(d,distance(a,b,p))
    end
    n,d
end
winding_number(v,p)=winding(polygon(v),integer_point(p))[1]
function contour_hits_cut(v)
    for (a,b) in edges(polygon(v))
        ((a[2]==0&&a[1]<=0)||(b[2]==0&&b[1]<=0))&&return true
        if a[2]<0<b[2]||b[2]<0<a[2]
            n=a[1]*b[2]-b[1]*a[2];d=b[2]-a[2]
            (n==0||(n<0)!=(d<0))&&return true
        end
    end
    false
end
# Error-free FastTwoSum expansions.
function insert_partial(parts,x)
    out=Float64[]
    for y in parts
        if abs(x)<abs(y);x,y=y,x;end
        hi=x+y;lo=y-(hi-x)
        if lo!=0;push!(out,lo);end
        x=hi
    end
    if x!=0;push!(out,x);end
    out
end
mutable struct Acc
    s::Vector{Vector{Float64}}
end
Acc()=Acc([Float64[],Float64[]])
function accumulate!(acc,z)
    for j in 1:2;acc.s[j]=insert_partial(acc.s[j],z[j]);end
end
parts(acc::Acc)=[(get(acc.s[1],i,0.),get(acc.s[2],i,0.)) for i in 1:max(length.(acc.s)...)]
value(acc::Acc)=checked(map(x->foldl(+,x;init=0.),acc.s)...)
function laurent(z,terms)
    acc=Acc()
    for (p,r,m) in terms
        u=sub(z,p);d=u
        for _ in 2:m;d=mul(d,u);end
        accumulate!(acc,divide(r,d))
    end
    value(acc)
end
function integrate(v,terms,n)
    acc=Acc()
    for (a,b) in edges(v)
        a=Float64.(a);b=Float64.(b);d=sub(b,a);step=scale(d,1/n)
        for j in 0:n-1;accumulate!(acc,mul(laurent(add(a,scale(d,(j+.5)/n)),terms),step));end
    end
    value(acc)
end
function laurent_contour_integral(vertices,terms,subdivisions=64)
    v=polygon(vertices)
    terms isa AbstractVector&&1<=length(terms)<=16||throw(ArgumentError("Expected 1–16 Laurent terms"))
    subdivisions isa Integer&&!(subdivisions isa Bool)&&1<=subdivisions<=2048&&length(v)*3*subdivisions<=32768||
      throw(ArgumentError("Subdivision budget exceeded"))
    ts=map(terms) do t
        (t isa Tuple||t isa AbstractVector)&&length(t)==3||throw(ArgumentError("Expected pole,residue,order"))
        p,r,m=t;m isa Integer&&!(m isa Bool)&&1<=m<=4||throw(ArgumentError("Expected pole order 1–4"))
        (integer_point(p),point(r),Int(m))
    end
    info=[winding(v,p) for (p,_,_) in ts]
    groups=Dict();keys_in_order=[]
    for ((p,r,m),(n,d)) in zip(ts,info)
        k=(p,m)
        if !haskey(groups,k);groups[k]=(Acc(),n,d);push!(keys_in_order,k);end
        accumulate!(groups[k][1],r)
    end
    equivalent=[];acc=Acc();derivative_bound=0.
    for (p,m) in keys_in_order
        g,n,d=groups[(p,m)]
        for r in parts(g)
            push!(equivalent,(p,r,m))
            derivative_bound+=hypot(r...)*m*(m+1)/d^(m+2)
            if m==1;for _ in 1:abs(n);accumulate!(acc,scale(r,sign(n)));end;end
        end
    end
    r,s=value(acc);prediction=checked(-2*pi*s,2*pi*r)
    coarse=integrate(v,equivalent,subdivisions);fine=integrate(v,equivalent,2*subdivisions)
    length_cube=sum(hypot(b[1]-a[1],b[2]-a[2])^3 for (a,b) in edges(v))
    truncation_bound=length_cube*derivative_bound/(24*(2*subdivisions)^2)
    (integral=fine,prediction=prediction,windings=first.(info),minDistance=minimum(last.(info)),truncationBound=truncation_bound,
      errorEstimate=hypot(sub(fine,coarse)...)/3,evaluations=length(v)*3*subdivisions)
end
end
