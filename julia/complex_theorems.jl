module ComplexTheoremsBackend
include("complex_maps.jl")
using .ComplexMaps: winding_number,complex_sqrt
export factored_argument_principle,polynomial_cauchy,polygon_monodromy
function countint(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"));Int64(x)
end
function arr(a,lo,hi)
    (a isa AbstractVector||a isa Tuple)&&lo<=length(a)<=hi||throw(ArgumentError("array shape"));a
end
point(p,lim=10^6)=Tuple(countint(x,-lim,lim) for x in arr(p,2,2))
polygon(v)=[point(p) for p in arr(v,2,256)]
clean(x)=x==0 ? 0.0 : x
function factored_argument_principle(vertices,zeros,poles)
    v=polygon(vertices);z=arr(zeros,0,32);p=arr(poles,0,32);length(z)+length(p)<=32||throw(ArgumentError("factor count"))
    groups=Dict{Tuple{Int64,Int64},Vector{Int64}}()
    for (inputs,field) in ((z,1),(p,2)), raw in inputs
        q,m=arr(raw,2,2);q=point(q);m=countint(m,1,16);g=get!(groups,q,[0,0]);g[field]+=m
    end
    zw=pw=0;factors=NamedTuple[]
    for q in sort(collect(keys(groups)))
        zm,pm=groups[q];net=zm-pm;w=nothing;rem=false
        if net!=0
            w=winding_number(v,q);if net>0;zw+=net*w;else;pw-=net*w;end
        else
            try;winding_number(v,q)
            catch e
                e isa ArgumentError&&e.msg=="Pole lies on contour"||rethrow();rem=true
            end
        end
        push!(factors,(point=q,zeroMultiplicity=zm,poleMultiplicity=pm,canceledMultiplicity=min(zm,pm),netMultiplicity=net,winding=w,removableOnContour=rem))
    end
    (factors=factors,zerosWindingTotal=zw,polesWindingTotal=pw,argumentWinding=zw-pw)
end
add(a,b)=(a[1]+b[1],a[2]+b[2])
mul(a,b)=(a[1]*b[1]-a[2]*b[2],a[1]*b[2]+a[2]*b[1])
scale(a,s)=(a[1]*s,a[2]*s)
bigpoint(p)=Tuple(Int128.(p))
showpoint(p)=Tuple(string.(p))
function polynomial_cauchy(vertices,coefficients,center,order)
    v=polygon(vertices);a=point(center,32);coeff=[bigpoint(point(p)) for p in arr(coefficients,1,9)];k=countint(order,0,8);w=winding_number(v,a);ab=bigpoint(a)
    shifted=[coeff[end]]
    for i in length(coeff)-1:-1:1
        old=shifted;shifted=[add(mul(ab,old[1]),coeff[i])]
        for j in 2:length(old);push!(shifted,add(mul(ab,old[j]),old[j-1]));end
        push!(shifted,old[end])
    end
    c=k<length(shifted) ? shifted[k+1] : (Int128(0),Int128(0));derivative=scale(c,Int128(factorial(k)));normalized=scale(c,Int128(w))
    (winding=w,order=k,taylorCoefficients=showpoint.(shifted),coefficient=showpoint(c),derivative=showpoint(derivative),integralOverTwoPiI=showpoint(normalized),integral=(clean(-2pi*Float64(normalized[2])),clean(2pi*Float64(normalized[1]))))
end
angle(a,b)=atan(a[1]*b[2]-a[2]*b[1],a[1]*b[1]+a[2]*b[2])
function sum2(a,b)
    s=a+b;z=s-a;s,(a-(s-z))+(b-z)
end
function valueat(p,phase)
    r=hypot(p...);rt=sqrt(r)
    (log=(log(r),phase),sqrt=(clean(rt*cos(phase/2)),clean(rt*sin(phase/2))))
end
function polygon_monodromy(vertices,start_sheet=0)
    v=polygon(vertices);sheet=countint(start_sheet,-32,32);w=winding_number(v,(0,0));a=v[1];initial=atan(a[2],a[1])+2pi*sheet
    sg=iseven(sheet) ? 1 : -1;principal=complex_sqrt(a);phase=initial;correction=0.0
    deltas=Float64[];phases=[phase];values=[(log=(log(hypot(a...)),phase),sqrt=Tuple(clean(sg*x) for x in principal))]
    for i in eachindex(v)
        b=v[mod1(i+1,length(v))];delta=angle(v[i],b);phase,e=sum2(phase,delta);correction+=e
        push!(deltas,delta);push!(phases,phase+correction);push!(values,valueat(b,phase+correction))
    end
    terminal=initial+2pi*w;res=phase+correction-terminal;abs(res)<=1e-9||error("numeric angle trace inconsistent with exact winding")
    sign=iseven(w) ? 1 : -1;end_sign=sg*sign;phases[end]=terminal;values[end]=(log=(values[1].log[1],terminal),sqrt=Tuple(clean(end_sign*x) for x in principal))
    (winding=w,startSheet=sheet,endSheet=sheet+w,sqrtSignChange=sign,logImaginaryChange=clean(2pi*w),deltas=deltas,phases=phases,values=values,closureResidual=clean(res))
end
end
