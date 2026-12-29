"""Finite-data diagnostics for sampled maps and flows. See docs/diagnostics.md."""
module Diagnostics
export lyapunov, bifurcation_sweep, detect_period, poincare_section, recurrence_stats

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) || throw(ArgumentError("Expected a finite number"))
    Float64(x)
end
function index(i, lo=1)
    i isa Integer && !(i isa Bool) && lo <= i <= typemax(Int) || throw(ArgumentError("Invalid count or index"))
    Int(i)
end
function vector(x, n=nothing)
    x isa AbstractVector && !isempty(x) && (isnothing(n) || length(x) == n) ||
        throw(ArgumentError("Invalid vector dimension"))
    finite.(x)
end
function path(points)
    points isa AbstractMatrix && size(points,1) >= 2 && size(points,2) >= 1 ||
        throw(ArgumentError("Expected at least two rows of samples"))
    finite.(points)
end
magnitude(v) = finite(foldl(hypot,v; init=0.0))

function lyapunov(mapping, tangent, x, u, steps, dt=1, burn=0)
    steps, burn = index(steps), index(burn,0)
    dt = finite(dt)
    dt > 0 || throw(ArgumentError("Expected positive time per step"))
    x = vector(x)
    function unit(z)
        length = magnitude(z)
        length > 0 || throw(ArgumentError("Tangent direction collapsed"))
        z ./ length, log(length)
    end
    u, _ = unit(vector(u,length(x)))
    growth = 0.0
    for i in 1:Base.checked_add(steps,burn)
        u, g = unit(vector(tangent(copy(x),copy(u)),length(x)))
        x = vector(mapping(copy(x)),length(x))
        if i > burn
            growth += g
        end
    end
    (state=x,direction=u,exponent=finite(growth/steps/dt))
end

function bifurcation_sweep(mapping, parameters, x0, burn, keep)
    burn, keep = index(burn,0), index(keep)
    params = vector(parameters)
    n = Base.checked_add(burn,keep)
    rows = zeros(length(params),keep)
    for (j,p) in enumerate(params)
        x = finite(x0)
        for i in 1:n
            x = finite(mapping(p,x))
            if i > burn
                rows[j,i-burn] = x
            end
        end
    end
    rows
end

function detect_period(values, maxperiod, tolerance)
    x, tol = vector(values), finite(tolerance)
    tol >= 0 || throw(ArgumentError("Expected non-negative tolerance"))
    n = length(x)
    for lag in 1:min(index(maxperiod),n÷3)
        all(i -> abs(x[i]-x[i-lag]) <= tol, n-2lag+1:n) && return lag
    end
    0
end

function poincare_section(points, axis, level, direction=1)
    z, axis, level = path(points), index(axis), finite(level)
    axis <= size(z,2) && index(direction,-1) <= 1 || throw(ArgumentError("Invalid section"))
    hits = Vector{Float64}[]
    for i in 2:size(z,1)
        a, b = z[i-1,:], z[i,:]
        if (a[axis] < level <= b[axis] && direction >= 0) || (b[axis] <= level < a[axis] && direction <= 0)
            s = (level-a[axis])/finite(b[axis]-a[axis])
            row = finite.((1-s)*a + s*b)
            row[axis] = level
            push!(hits,row)
        end
    end
    hits
end

function recurrence_stats(points, small, large, skip=0)
    z, skip = path(points), index(skip,0)
    a, b, n = finite(small), finite(large), size(z,1)
    0 < a < b && skip < n-1 || throw(ArgumentError("Invalid radii or exclusion window"))
    width = log(b)-log(a)
    width > 0 || throw(ArgumentError("Indistinguishable log radii"))
    pairs = inner = outerCount = 0
    for i in 1:n, j in i+skip+1:n
        d = magnitude(z[i,:]-z[j,:])
        pairs += 1
        inner += d <= a
        outerCount += d <= b
    end
    (pairs=pairs, inner=inner, outer=outerCount, dimension=inner == 0 ? nothing : log(outerCount/inner)/width)
end
end
