"""Complete real elliptic integrals in the modulus convention. See docs/elliptic.md."""
module Elliptic

export elliptic_k, elliptic_e, elliptic_k_from_complement

function complement(k)
    k isa Real && !(k isa Bool) && -1 <= k <= 1 ||
        throw(ArgumentError("Expected a modulus in [-1, 1]"))
    x = Float64(k)
    return sqrt((1 - x) * (1 + x))
end

# Arithmetic–geometric mean and the E/K correction, DLMF §19.8(i).
function complete(kprime, second_kind=false)
    if kprime == 0
        return second_kind ? 1.0 : Inf
    end
    a, b, weight = 1.0, kprime, 1.0
    ratio = second_kind ? (1 + b * b) / 2 : 1.0
    while abs(a - b) > eps(Float64) * a
        if second_kind
            ratio -= weight * ((a - b) / 2)^2
        end
        a, b = (a + b) / 2, sqrt(a * b)
        weight *= 2
    end
    return pi * ratio / (a + b)
end

"""First kind, K(k), for |k| ≤ 1. Returns +∞ at either endpoint."""
elliptic_k(k) = complete(complement(k))

"""Second kind, E(k), for |k| ≤ 1. Returns 1 at either endpoint."""
elliptic_e(k) = complete(complement(k), true)

"""K(k) from k′ = √(1 − k²) in [0, 1], even when k would round to one."""
function elliptic_k_from_complement(kprime)
    kprime isa Real && !(kprime isa Bool) && 0 <= kprime <= 1 ||
        throw(ArgumentError("Expected a complementary modulus in [0, 1]"))
    return complete(Float64(kprime))
end

end
