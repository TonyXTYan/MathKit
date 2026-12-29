"""Separable systems q′ = drift(p), p′ = kick(q). See docs/symplectic.md."""
module Symplectic

export symplectic_euler_kick_step, symplectic_euler_drift_step, velocity_verlet_step,
       position_verlet_step, ruth3_step, yoshida4_step, yoshida6_step

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected finite numbers throughout the step"))
    Float64(x)
end

function vector(values, size=nothing)
    values isa AbstractVector && !isempty(values) && (size === nothing || length(values) == size) ||
        throw(ArgumentError("Expected non-empty vectors of equal length"))
    [finite(x) for x in values]
end

function step(stages, drift, kick, q, p, h)
    q = vector(q)
    p = vector(p, length(q))
    applicable(drift, p) && applicable(kick, q) || throw(ArgumentError("Expected drift and kick functions"))
    h = finite(h)
    h == 0 && return (q=q, p=p)
    for (kind, weight) in stages
        dt = finite(weight*h)
        dt == 0 && throw(ArgumentError("Step too small to resolve a stage"))
        target = kind == :D ? q : p
        rate = vector(kind == :D ? drift(copy(p)) : kick(copy(q)), length(q))
        @. target = finite(target + dt*rate)
    end
    (q=q, p=p)
end

# Combine adjacent half kicks when composing velocity Verlet steps.
function verlet(weights)
    stages = Tuple{Symbol,Float64}[]
    previous = 0
    for w in weights
        push!(stages, (:K, (previous+w)/2), (:D, w))
        previous = w
    end
    push!(stages, (:K, previous/2))
end

function triple(weights, power)
    a = 1/(2 - 2^(1/power))
    [scale*w for scale in (a, 1-2*a, a) for w in weights]
end

const RUTH = [(:K, 7/24), (:D, 2/3), (:K, 3/4), (:D, -2/3), (:K, -1/24), (:D, 1.)]
const FOURTH = triple([1], 3)
const Y4 = verlet(FOURTH)
const Y6 = verlet(triple(FOURTH, 5))

symplectic_euler_kick_step(d, k, q, p, h) = step(((:K, 1.), (:D, 1.)), d, k, q, p, h)
symplectic_euler_drift_step(d, k, q, p, h) = step(((:D, 1.), (:K, 1.)), d, k, q, p, h)
position_verlet_step(d, k, q, p, h) = step(((:D, 0.5), (:K, 1.), (:D, 0.5)), d, k, q, p, h)
velocity_verlet_step(d, k, q, p, h) = step(((:K, 0.5), (:D, 1.), (:K, 0.5)), d, k, q, p, h)
ruth3_step(d, k, q, p, h) = step(RUTH, d, k, q, p, h)
yoshida4_step(d, k, q, p, h) = step(Y4, d, k, q, p, h)
yoshida6_step(d, k, q, p, h) = step(Y6, d, k, q, p, h)
end
