"""Exact bounded sparse polynomial jets and oriented vector-field integrals."""
module Fields
export multivariable_polynomial_jet,polynomial_directional,field_jet,polynomial_box_integral,
    rectangle_theorems,box_theorem,stokes_rectangle
const DEN=big(216000)
const MD=big(60)
function integer(x,limit)
    x isa Integer&&!(x isa Bool)&&-limit<=x<=limit||throw(ArgumentError("Expected bounded integer"))
    big(x)
end
function vector(x,n=length(x))
    x isa AbstractVector&&length(x)==n&&n in (2,3)||throw(ArgumentError("Expected 2D or 3D vector"))
    [integer(v,100) for v in x]
end
struct Term
    c::BigInt
    e::Vector{Int}
end
function polynomial(p,n)
    p isa AbstractVector&&length(p)<=64||throw(ArgumentError("Expected at most 64 terms"))
    result=Term[]
    for t in p
        t isa AbstractVector&&length(t)==n+1||throw(ArgumentError("Expected coefficient and powers"))
        c=integer(t[1],1000);e=t[2:end]
        all(x->x isa Integer&&!(x isa Bool)&&0<=x<=4,e)&&sum(e)<=4||throw(ArgumentError("Expected total degree <=4"))
        push!(result,Term(c,Int.(e)))
    end
    result
end
function field(f,n)
    f isa AbstractVector&&length(f)==n||throw(ArgumentError("Expected square vector field"))
    [polynomial(p,n) for p in f]
end
function orient(o)
    o isa Integer&&!(o isa Bool)&&o in (-1,1)||throw(ArgumentError("Orientation must be ±1"))
    big(o)
end
evaluate(p,x)=sum((t.c*prod(x[i]^e for (i,e) in enumerate(t.e)) for t in p);init=big(0))
function partial(p,j)
    result=Term[]
    for t in p
        t.e[j]>0||continue
        e=copy(t.e);c=t.c*e[j];e[j]-=1;push!(result,Term(c,e))
    end
    result
end
gradient(p,x)=[evaluate(partial(p,j),x) for j in eachindex(x)]
function multivariable_polynomial_jet(terms,point)
    x=vector(point);p=polynomial(terms,length(x));g=gradient(p,x)
    (value=string(evaluate(p,x)),gradient=string.(g),hessian=[string.(gradient(partial(p,i),x)) for i in eachindex(x)])
end
function polynomial_directional(terms,point,direction)
    x=vector(point);d=vector(direction,length(x));p=polynomial(terms,length(x))
    derivative=sum(gradient(p,x).*d)
    (derivative=string(derivative),tangent=string(evaluate(p,x)+derivative))
end
function determinant(j)
    length(j)==2&&return j[1][1]*j[2][2]-j[1][2]*j[2][1]
    j[1][1]*(j[2][2]*j[3][3]-j[2][3]*j[3][2])-j[1][2]*(j[2][1]*j[3][3]-j[2][3]*j[3][1])+j[1][3]*(j[2][1]*j[3][2]-j[2][2]*j[3][1])
end
function field_jet(components,point)
    x=vector(point);n=length(x);f=field(components,n);j=[gradient(p,x) for p in f]
    curl=n==2 ? [j[2][1]-j[1][2]] : [j[3][2]-j[2][3],j[1][3]-j[3][1],j[2][1]-j[1][2]]
    (value=[string(evaluate(p,x)) for p in f],jacobian=[string.(r) for r in j],
     divergence=string(sum(j[i][i] for i in 1:n)),curl=string.(curl),determinant=string(determinant(j)))
end
function rational(n)
    g=gcd(n,DEN);d=DEN÷g;d==1 ? string(n÷g) : string(n÷g,"/",d)
end
function bounds(lower,upper,n=length(lower))
    lo=vector(lower,n);hi=vector(upper,n)
    all(lo.<hi)||throw(ArgumentError("Expected strictly increasing bounds"))
    lo,hi
end
function integral(p,lo,hi,axes)
    total=big(0)
    for t in p
        c=t.c*MD^(3-length(axes))
        for (i,e) in enumerate(t.e)
            c*=i in axes ? (hi[i]^(e+1)-lo[i]^(e+1))*(MD÷(e+1)) : lo[i]^e
        end
        total+=c
    end
    total
end
function polynomial_box_integral(terms,lower,upper)
    lo,hi=bounds(lower,upper);rational(integral(polynomial(terms,length(lo)),lo,hi,eachindex(lo)))
end
function face(p,lo,hi,axis,at,axes)
    x=copy(lo);x[axis]=at;integral(p,x,hi,axes)
end
function rectangle(f,lo,hi,i,j,o,with_flux)
    edge=o.*[face(f[i],lo,hi,j,lo[j],[i]),face(f[j],lo,hi,i,hi[i],[j]),
        -face(f[i],lo,hi,j,hi[j],[i]),-face(f[j],lo,hi,i,lo[i],[j])]
    curl=o*(integral(partial(f[j],i),lo,hi,[i,j])-integral(partial(f[i],j),lo,hi,[i,j]))
    r=(circulation=rational(sum(edge)),curlIntegral=rational(curl),circulationEdges=rational.(edge))
    if with_flux
        flux=o.*[-face(f[j],lo,hi,j,lo[j],[i]),face(f[i],lo,hi,i,hi[i],[j]),
            face(f[j],lo,hi,j,hi[j],[i]),-face(f[i],lo,hi,i,lo[i],[j])]
        div=o*(integral(partial(f[i],i),lo,hi,[i,j])+integral(partial(f[j],j),lo,hi,[i,j]))
        return merge(r,(flux=rational(sum(flux)),divergenceIntegral=rational(div),fluxEdges=rational.(flux)))
    end
    r
end
function rectangle_theorems(components,lower,upper,orientation=1)
    lo,hi=bounds(lower,upper,2);rectangle(field(components,2),lo,hi,1,2,orient(orientation),true)
end
function box_theorem(components,lower,upper,orientation=1)
    lo,hi=bounds(lower,upper,3);f=field(components,3);o=orient(orientation);flux=BigInt[]
    for i in 1:3
        axes=[j for j in 1:3 if i!=j];push!(flux,-o*face(f[i],lo,hi,i,lo[i],axes));push!(flux,o*face(f[i],lo,hi,i,hi[i],axes))
    end
    div=o*sum(integral(partial(f[i],i),lo,hi,1:3) for i in 1:3)
    (flux=rational(sum(flux)),divergenceIntegral=rational(div),faceFlux=rational.(flux))
end
function stokes_rectangle(components,axis,fixed,lower,upper,orientation=1)
    axis isa Integer&&!(axis isa Bool)&&0<=axis<=2||throw(ArgumentError("Expected normal axis 0–2"))
    a,b=bounds(lower,upper,2);z=integer(fixed,100);lo=fill(z,3);hi=fill(z,3)
    i=mod(axis+1,3)+1;j=mod(axis+2,3)+1;lo[i]=a[1];lo[j]=a[2];hi[i]=b[1];hi[j]=b[2]
    rectangle(field(components,3),lo,hi,i,j,orient(orientation),false)
end
end
