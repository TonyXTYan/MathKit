using Test
include("../julia/elliptic.jl")
using .Elliptic

@testset "Complete elliptic integrals" begin
    @test elliptic_k(0) == elliptic_e(0) == elliptic_k_from_complement(1) == pi/2
    @test elliptic_k(-1) == elliptic_k(1) == elliptic_k_from_complement(0) == Inf
    @test elliptic_e(-1) == elliptic_e(1) == 1

    # Midpoint quadrature of the defining integrals.
    n = 1024
    h = pi/(2*n)
    for k in (0.125, 0.5, 0.9, 0.99, 0.999)
        roots = [sqrt(1 - (k*sin((i + 0.5)*h))^2) for i in 0:n-1]
        first, second = h*sum(inv, roots), h*sum(roots)
        for x in (k, -k)
            @test elliptic_k(x) ≈ first rtol=1e-14
            @test elliptic_e(x) ≈ second rtol=1e-14
        end
        @test elliptic_k_from_complement(sqrt(1-k*k)) ≈ first rtol=1e-14
    end

    # DLMF §19.12 to first order in r = k′².
    for d in (2.0^-30, 2.0^-40, 2.0^-53)
        r = 2*d - d*d
        z = log(4/sqrt(r))
        @test elliptic_k(1-d) ≈ z + r*(z-1)/4 rtol=3e-15
        @test elliptic_e(1-d) ≈ 1 + r*(z-0.5)/2 rtol=3e-15
    end
    for q in (1e-12, 1e-120, 1e-300, nextfloat(0.0))
        @test elliptic_k_from_complement(q) ≈ log(4) - log(q) rtol=2e-15
    end

    for f in (elliptic_k, elliptic_e, elliptic_k_from_complement)
        for bad in (nextfloat(1.0), -2, NaN, -Inf, Inf, "1", true, nothing)
            @test_throws ArgumentError f(bad)
        end
    end
    @test_throws ArgumentError elliptic_k_from_complement(-nextfloat(0.0))
end
