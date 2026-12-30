"""Polynomial calculus, Newton interpolation and fixed-grid quadrature."""
module Calculus
export polynomial_value, polynomial_jet, derivative_coefficients, antiderivative_coefficients,
       polynomial_integral, newton_coefficients, evaluate_newton, trapezoid, simpson

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected finite real numbers throughout"))
    Float64(x)
end
function vector(a)
    (a isa Tuple || a isa AbstractVector) && !isempty(a) ||
        throw(ArgumentError("Expected a non-empty array"))
    Float64[finite(x) for x in a]
end
function polynomial_value(a,x)
    a,x = vector(a),finite(x)
    p = 0.0
    for c in reverse(a)
        p = finite(x*p+c)
    end
    p
end
function polynomial_jet(a,x)
    a,x = vector(a),finite(x)
    value = first = second = 0.0
    for c in reverse(a)
        second = finite(x*second+2*first)
        first = finite(x*first+value)
        value = finite(x*value+c)
    end
    (value,first,second)
end
function derivative_coefficients(a)
    a = vector(a)
    length(a) == 1 ? [0.0] : [finite((i-1)*a[i]) for i in 2:length(a)]
end
function antiderivative_coefficients(a)
    result = [0.0]
    for (i,v) in enumerate(vector(a))
        c = v/i
        i > 1 && v != 0 && abs(c) < floatmin(Float64) &&
            throw(ArgumentError("Primitive coefficient is under-resolved"))
        push!(result,c)
    end
    result
end
function polynomial_integral(a,lo,hi)
    a,lo,hi = vector(a),finite(lo),finite(hi)
    lo == hi && return 0.0
    width = finite(hi-lo)
    c = antiderivative_coefficients(a)
    p = q = 0.0
    for i in reverse(eachindex(c))
        q = finite(lo*q+p)
        if i > 1
            p = finite(hi*p+c[i])
        end
    end
    finite(width*q)
end
function nodes(x)
    x = vector(x)
    length(x) <= 512 && all(x[i] != x[j] for i in eachindex(x) for j in 1:i-1) ||
        throw(ArgumentError("Expected at most 512 distinct interpolation nodes"))
    x
end
function newton_coefficients(x,y)
    x,c = nodes(x),vector(y)
    length(x) == length(c) || throw(ArgumentError("Expected one value per node"))
    for order in 1:length(x)-1
        for i in length(x):-1:order+1
            span = finite(x[i]-x[i-order])
            c[i] = finite((c[i]-c[i-1])/span)
        end
    end
    c
end
function evaluate_newton(x,c,t)
    x,c,t = nodes(x),vector(c),finite(t)
    length(x) == length(c) || throw(ArgumentError("Expected one coefficient per node"))
    p = c[end]
    for i in length(c)-1:-1:1
        p = finite(p*finite(t-x[i])+c[i])
    end
    p
end
function quadrature(f,lo,hi,n,use_simpson)
    n isa Integer && !(n isa Bool) && 1 <= n <= 1_000_000 && (!use_simpson || iseven(n)) ||
        throw(ArgumentError("Expected 1–1000000 panels (even for Simpson)"))
    lo,hi = finite(lo),finite(hi)
    lo == hi && return 0.0
    sign = lo < hi ? 1.0 : -1.0
    if sign < 0
        lo,hi = hi,lo
    end
    width = finite(hi-lo)
    h = width/n
    h > 0 || throw(ArgumentError("Grid spacing is unresolved"))
    total = correction = 0.0
    previous = lo
    for i in 0:n
        x = i == n ? hi : finite(lo+i*h)
        (i == 0 || (previous < x <= hi && abs((x-previous)/h-1) <= 1e-8)) ||
            throw(ArgumentError("Grid spacing is unresolved or materially unequal"))
        previous = x
        w = use_simpson ? ((i == 0 || i == n ? 1 : isodd(i) ? 4 : 2)/(3*n)) :
                          ((i == 0 || i == n ? 0.5 : 1)/n)
        value = finite(f(x))
        weighted = finite(w*value)
        value != 0 && abs(weighted) < floatmin(Float64) &&
            throw(ArgumentError("Weighted quadrature term is under-resolved"))
        term = finite(weighted-correction)
        nxt = finite(total+term)
        correction = finite((nxt-total)-term)
        total = nxt
    end
    finite(sign*(width*total))
end
trapezoid(f,lo,hi,n) = quadrature(f,lo,hi,n,false)
simpson(f,lo,hi,n) = quadrature(f,lo,hi,n,true)
end
