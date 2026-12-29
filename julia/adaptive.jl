"""Explicit vector methods for y′ = f(t, y). See docs/adaptive.md."""
module Adaptive

export euler_step, heun_step, ralston_step, integrate_adaptive

# Stage times, strict lower triangle, advancing weights, lower-order weights.
const EULER = (c=(0,), a=((),),
    high=(1,), low=())

const HEUN = (c=(0, 1), a=((), (1,)),
    high=(1/2, 1/2), low=())

const RALSTON = (c=(0, 2/3), a=((), (2/3,)),
    high=(1/4, 3/4), low=())

const DOPRI5 = (c=(0, 1/5, 3/10, 4/5, 8/9, 1, 1), a=(
        (),
        (1/5,),
        (3/40, 9/40),
        (44/45, -56/15, 32/9),
        (19372/6561, -25360/2187, 64448/6561, -212/729),
        (9017/3168, -355/33, 46732/5247, 49/176, -5103/18656),
        (35/384, 0, 500/1113, 125/192, -2187/6784, 11/84)
    ),
    high=(35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0),
    low=(5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40))

const RKF45 = (c=(0, 1/4, 3/8, 12/13, 1, 1/2), a=(
        (),
        (1/4,),
        (3/32, 9/32),
        (1932/2197, -7200/2197, 7296/2197),
        (439/216, -8, 3680/513, -845/4104),
        (-8/27, 2, -3544/2565, 1859/4104, -11/40)
    ),
    high=(16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55),
    low=(25/216, 0, 1408/2565, 2197/4104, -1/5, 0))

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected finite numbers throughout the step"))
    Float64(x)
end

function vector(x, n=nothing)
    x isa AbstractVector && !isempty(x) && (n === nothing || length(x) == n) ||
        throw(ArgumentError("Expected a non-empty vector matching the state"))
    [finite(v) for v in x]
end

function stage_time(t, h, stop, c)
    c == 0 && return t
    c == 1 && return stop
    s = finite(t + c*h)
    (s == t || s == stop) && throw(ArgumentError("Step cannot resolve an interior stage"))
    s
end

function rk(f, t, y, h, stop, table)
    slopes = Vector{Float64}[]
    function increment(row)
        v = zeros(length(y))
        for (a, k) in zip(row, slopes)
            v .+= a .* k
        end
        finite.(h .* v)
    end
    shifted(row) = finite.(y .+ increment(row))
    for (c, row) in zip(table.c, table.a)
        point = shifted(row)
        time = stage_time(t, h, stop, c)
        push!(slopes, vector(f(time, point), length(y)))
    end
    error = isempty(table.low) ? Float64[] : increment(table.high .- table.low)
    shifted(table.high), error
end

function fixed(f, t, y, h, table)
    t, y, h = finite(t), vector(y), finite(h)
    applicable(f, t, y) || throw(ArgumentError("Expected a derivative function"))
    h == 0 && return y
    stop = finite(t+h)
    stop == t && throw(ArgumentError("Step cannot advance time"))
    first(rk(f, t, y, h, stop, table))
end

euler_step(f, t, y, h) = fixed(f, t, y, h, EULER)
heun_step(f, t, y, h) = fixed(f, t, y, h, HEUN)
ralston_step(f, t, y, h) = fixed(f, t, y, h, RALSTON)

# Fixed-depth Bulirsch–Stoer on increments to retain small differences.
function extrapolate(f, t, y, h, stop)
    shifted(z) = finite.(y .+ z)
    first_slope = vector(f(t, copy(y)), length(y))
    function midpoint(n)
        d = h/n
        left, right = zeros(length(y)), d .* first_slope
        for j in 1:n-1
            slope = vector(f(stage_time(t, h, stop, j/n), shifted(right)), length(y))
            left, right = right, left .+ 2d .* slope
        end
        last = vector(f(stop, shifted(right)), length(y))
        @. left/2 + right/2 + d*last/2
    end
    a, b, c = map(midpoint, (2, 4, 6))
    low = @. c + (c-b)*4/5
    error = @. finite((low - (b + (b-a)/3))/8)
    shifted(low .+ error), error
end

"""Integrate to target in either direction. initial_step is a positive magnitude."""
function integrate_adaptive(f, t, y, target; method="dopri5", initial_step=nothing,
                            atol=1e-9, rtol=1e-6, max_steps=10000)
    t, y, target = finite(t), vector(y), finite(target)
    applicable(f, t, y) || throw(ArgumentError("Expected a derivative function"))
    span = finite(target-t)
    size = initial_step === nothing ? abs(span) : finite(initial_step)
    atol, rtol = finite(atol), finite(rtol)
    method isa AbstractString && method in ("dopri5", "rkf45", "bs") && atol > 0 && rtol >= 0 &&
        max_steps isa Integer && !(max_steps isa Bool) && max_steps > 0 &&
        (initial_step === nothing || size > 0) ||
        throw(ArgumentError("Invalid method, tolerances or step limits"))
    accepted = rejected = 0
    while t != target
        accepted + rejected < max_steps || throw(ArgumentError("Step attempt limit exceeded"))
        remaining = target-t
        h = copysign(min(size, abs(remaining)), span)
        stop = h == remaining ? target : t+h
        stop == t && throw(ArgumentError("Step cannot advance time"))
        new, error = method == "bs" ? extrapolate(f, t, y, h, stop) :
            rk(f, t, y, h, stop, method == "dopri5" ? DOPRI5 : RKF45)
        scale = @. finite(atol + rtol*max(abs(y), abs(new)))
        norm = maximum(abs.(error) ./ scale)
        if norm <= 1
            t, y = stop, new
            accepted += 1
        else
            rejected += 1
        end
        factor = norm == 0 ? 5.0 : clamp(0.9*norm^(-0.2), 0.2, 5.0)
        size = abs(h)*factor
    end
    (time=target, state=y, accepted=accepted, rejected=rejected)
end

end
