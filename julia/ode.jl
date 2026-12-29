"""Fixed steps for the real vector system y′ = f(t, y). See docs/ode.md."""
module ODE

export midpoint_step, rk4_step

function checked_number(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected finite numbers throughout the step"))
    return Float64(x)
end

function vector(values, n=nothing)
    values isa AbstractVector && !isempty(values) && (n === nothing || length(values) == n) ||
        throw(ArgumentError("Expected a non-empty vector with the same length as the state"))
    return [checked_number(x) for x in values]
end

function step(f, t, state, h, fourth_order)
    y = vector(state)
    t, h = checked_number(t), checked_number(h)
    applicable(f, t, y) || throw(ArgumentError("Expected a derivative function"))
    h == 0 && return y
    mid, stop = t + h / 2, checked_number(t + h)
    (mid == t || mid == stop) && throw(ArgumentError("Time step is too small to resolve its midpoint"))

    slope(time, point) = vector(f(time, point), length(y))
    shift(dt, k) = checked_number.(y .+ dt .* k)
    k1 = slope(t, copy(y))
    k2 = slope(mid, shift(h / 2, k1))
    fourth_order || return shift(h, k2)

    k3 = slope(mid, shift(h / 2, k2))
    k4 = slope(stop, shift(h, k3))
    gradient = @. k1 / 6 + k2 / 3 + k3 / 3 + k4 / 6
    return shift(h, gradient)
end

"""Advance y from t to t + h by the explicit midpoint method (order two)."""
midpoint_step(f, t, y, h) = step(f, t, y, h, false)

"""Advance y from t to t + h by classical Runge–Kutta (order four)."""
rk4_step(f, t, y, h) = step(f, t, y, h, true)

end
