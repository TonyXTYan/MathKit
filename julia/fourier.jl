"""Periodic planar signals. Points are (x, y), terms are (k, x, y). See docs/oscillations.md."""
module Fourier

export lissajous, fourier_coefficients, fourier_point

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected a finite real number"))
    Float64(x)
end

function angle(k, t)
    isinteger(finite(k)) && -2^53 < k < 2^53 ||
        throw(ArgumentError("Expected an integer frequency of magnitude below 2^53"))
    # A large k t is rounded before its whole turns come off, so add back the rounding error.
    k, t = Float64(k), rem(t, 1)
    product = k * t
    2π * (rem(product, 1) + fma(k, t, -product))
end

function components(item, n)
    (item isa Tuple || item isa AbstractVector) && length(item) == n ||
        throw(ArgumentError("Incorrect number of components"))
    item
end

point(z) = (finite(real(z)), finite(imag(z)))

"""Evaluate the two oscillators at t cycles, with phase in radians."""
function lissajous(t, p, q, phase=0)
    t = finite(t)
    sin(angle(p, t) + finite(phase)), sin(angle(q, t))
end

"""Direct normalised complex DFT, with positive Nyquist frequency."""
function fourier_coefficients(samples)
    points = ComplexF64[]
    for sample in samples
        x, y = components(sample, 2)
        push!(points, complex(finite(x), finite(y)))
    end
    n = length(points)
    n > 0 || throw(ArgumentError("Expected at least one sample"))
    map(0:n-1) do bin
        k = bin <= n ÷ 2 ? bin : bin - n
        z = sum(points[j+1] * cis(-2π * rem(k*j, n) / n) for j in 0:n-1)
        (k, point(z / n)...)
    end
end

"""Sum the supplied rotating vectors at t cycles."""
function fourier_point(terms, t)
    t = finite(t)
    z = 0.0 + 0.0im
    for term in terms
        k, x, y = components(term, 3)
        z += complex(finite(x), finite(y)) * cis(angle(k, t))
    end
    point(z)
end

end
