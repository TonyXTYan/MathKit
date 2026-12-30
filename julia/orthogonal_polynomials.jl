module OrthogonalPolynomials
export orthogonal_coefficients, orthogonal_jet, orthogonal_norm_squared, orthogonal_mode
function validate(family,n)
    family in ("hermite","laguerre") && n isa Integer && !(n isa Bool) && 0<=n<=12 || throw(ArgumentError("Expected hermite/laguerre, integer order 0..12"))
    # Validate before narrowing: unsigned predecessor arithmetic must not wrap.
    Int(n)
end
factors(f,k)=f=="hermite" ? (0,2,2*k) : (2*k+1,-1,k*k)
function orthogonal_coefficients(f,n)
    n=validate(f,n)
    prev,p=Int[],[1]
    g(q,j)=0<=j<length(q) ? q[j+1] : 0
    for k in 0:n-1
        a,b,c=factors(f,k)
        prev,p=p,[a*g(p,j)+b*g(p,j-1)-c*g(prev,j) for j in 0:k+1]
        all(v->abs(v)<=2^53-1,p)||throw(ArgumentError("Coefficient not exactly representable"))
    end
    p
end
function orthogonal_jet(f,n,x)
    n=validate(f,n)
    x isa Real && !(x isa Bool) && (f=="hermite" ? -8<=x<=8 : 0<=x<=32) || throw(ArgumentError("Expected finite x in allowed domain"))
    x=Float64(x)
    prev,p=(0.,0.,0.),(1.,0.,0.)
    for k in 0:n-1
        a,b,c=factors(f,k)
        z=a+b*x
        prev,p=p,(z*p[1]-c*prev[1],z*p[2]+b*p[1]-c*prev[2],z*p[3]+2*b*p[2]-c*prev[3])
    end
    collect(p)./(f=="hermite" ? 1 : factorial(n))
end
function orthogonal_norm_squared(f,n)
    n=validate(f,n)
    f=="hermite" ? 2^n*factorial(n)*sqrt(pi) : 1.
end
orthogonal_mode(f,n,x)=orthogonal_jet(f,n,x)[1]*exp(f=="hermite" ? -Float64(x)^2/2 : -Float64(x)/2)/sqrt(orthogonal_norm_squared(f,n))
end
