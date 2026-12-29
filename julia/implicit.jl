"""Small dense systems, centred differences and implicit vector steps. See docs/implicit.md."""
module Implicit

export solve_linear, gradient, jacobian, hessian, newton_solve, backward_euler_step,
       implicit_midpoint_step, trapezoidal_step, gauss_legendre4_step, radau_iia3_step, bdf2_step

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) ||
        throw(ArgumentError("Expected finite numbers throughout"))
    Float64(x)
end

function vector(x, n=nothing)
    x isa AbstractVector && !isempty(x) && (n === nothing || n == length(x)) ||
        throw(ArgumentError("Expected a non-empty vector of the required length"))
    [finite(v) for v in x]
end

magnitude(x) = maximum(abs, x)

"""Solve A x = b by row scaling and partial pivoting."""
function solve_linear(matrix, rhs)
    x = vector(rhs)
    n = length(x)
    matrix isa AbstractMatrix && size(matrix) == (n,n) || throw(ArgumentError("Expected a square matrix"))
    a = hcat(finite.(matrix), x)
    for i in 1:n
        scale = magnitude(a[i,1:n])
        scale > 0 || throw(ArgumentError("Singular system"))
        a[i,:] = finite.(a[i,:] ./ scale)
    end
    for k in 1:n
        pivot = k - 1 + argmax(abs.(a[k:end,k]))
        a[k,:], a[pivot,:] = a[pivot,:], a[k,:]
        abs(a[k,k]) > n*eps(Float64) || throw(ArgumentError("Numerically singular system"))
        for i in k+1:n
            factor = a[i,k]/a[k,k]
            for j in k+1:n+1
                a[i,j] = finite(a[i,j] - factor*a[k,j])
            end
        end
    end
    for i in n:-1:1
        v = a[i,end]
        for j in i+1:n
            v -= a[i,j]*x[j]
        end
        x[i] = finite(v/a[i,i])
    end
    x
end

function offset(x, i, delta)
    y = copy(x)
    y[i] = finite(y[i] + delta)
    y
end

width(x, power) = eps(Float64)^power * max(1.0, abs(x))

"""Rows are output components and columns are input coordinates."""
function jacobian(f, point)
    x = vector(point)
    derivatives(f, x, length(vector(f(copy(x)))))
end

function derivatives(f, x, m)
    J = zeros(m, length(x))
    for (j,v) in enumerate(x)
        h = width(v, 1/3)
        a = vector(f(offset(x,j,h)), m)
        b = vector(f(offset(x,j,-h)), m)
        J[:,j] = finite.((a .- b) ./ ((v+h)-(v-h)))
    end
    J
end

gradient(f, point) = vec(jacobian(p -> [f(p)], point))

"""Three-point diagonal and four-corner mixed second differences."""
function hessian(f, point)
    x = vector(point)
    value(p) = finite(f(copy(p)))
    centre = value(x)
    H = zeros(length(x),length(x))
    for (i,v) in enumerate(x)
        h = width(v, 1/4)
        a, b = offset(x,i,h), offset(x,i,-h)
        span = a[i] - b[i]
        H[i,i] = finite(2*((value(a)-centre)/(a[i]-v) - (centre-value(b))/(v-b[i]))/span)
        for j in 1:i-1
            d = width(x[j], 1/4)
            slope(p) = (value(offset(p,j,d)) - value(offset(p,j,-d))) / ((x[j]+d)-(x[j]-d))
            H[i,j] = H[j,i] = finite((slope(a)-slope(b))/span)
        end
    end
    H
end

"""Solve F(x) = 0 with a bound on the infinity norm of F."""
function newton_solve(f, initial; tolerance=1e-12, max_iterations=32)
    finite(tolerance) > 0 && max_iterations isa Integer && !(max_iterations isa Bool) && max_iterations > 0 ||
        throw(ArgumentError("Expected positive tolerance and iteration limit"))
    newton(f, vector(initial), tolerance, max_iterations, false)
end

function newton(f, initial, tolerance, limit, relative)
    root = initial
    evaluate(p) = vector(f(copy(p)), length(initial))
    r = evaluate(root)
    for iterations in 0:limit
        residual = magnitude(r)
        unit = relative ? max(magnitude(initial),magnitude(root)) : 1.0
        residual <= tolerance*unit && return (root=root, residual=residual, iterations=iterations)
        iterations == limit && break
        delta = solve_linear(derivatives(evaluate,root,length(r)),r)
        for j in 0:24
            trial = finite.(root .- (2.0^(-j)) .* delta)
            next = evaluate(trial)
            if magnitude(next) < residual
                root, r = trial, next
                break
            end
            j == 24 && throw(ArgumentError("Newton residual failed to decrease"))
        end
    end
    throw(ArgumentError("Newton iteration limit exceeded"))
end

# Stage times, stage weights and optional output weights. Eliminate known stages.
const d = sqrt(3)/6
const BE = ((1,), ((1,),), ())
const MID = ((1/2,), ((1/2,),), (1,))
const TRAP = ((1,), ((1/2,),), ())
const GL = ((1/2-d,1/2+d), ((1/4,1/4-d),(1/4+d,1/4)), (1/2,1/2))
const RADAU = ((1/3,1), ((5/12,-1/12),(3/4,1/4)), ())
const BDF = ((1,), ((2/3,),), ())

function implicit(table, f, t, state, h, previous=nothing)
    t, y, h = finite(t), vector(state), finite(h)
    n = length(y)
    applicable(f, t, y) || throw(ArgumentError("Expected a derivative function"))
    old = table === BDF ? vector(previous,n) : nothing
    h == 0 && return y
    stop = finite(t+h)
    stop == t && throw(ArgumentError("Step cannot advance time"))
    c, rows, weights = table
    times = map(c) do v
        s = v == 1 ? stop : finite(t + v*h)
        v != 1 && (s == t || s == stop) && throw(ArgumentError("Step cannot resolve an interior stage"))
        s
    end
    base = y
    if table === BDF
        base = @. finite(y + (y-old)/3)
    elseif table === TRAP
        start = vector(f(t,copy(y)), n)
        base = @. finite(y + h/2*start)
    end
    rates(z) = [vector(f(s,z[(j-1)*n+1:j*n]),n) for (j,s) in enumerate(times)]
    change(row,k,i) = h*sum(w*v[i] for (w,v) in zip(row,k))
    function residual(z)
        k = rates(z)
        [z[(j-1)*n+i] - v - change(row,k,i) for (j,row) in enumerate(rows) for (i,v) in enumerate(base)]
    end
    root = newton(residual, repeat(y,length(c)), 1e-12, 32, true).root
    isempty(weights) && return root[end-n+1:end]
    k = rates(root)
    [finite(v + change(weights,k,i)) for (i,v) in enumerate(y)]
end

backward_euler_step(f,t,y,h) = implicit(BE,f,t,y,h)
implicit_midpoint_step(f,t,y,h) = implicit(MID,f,t,y,h)
trapezoidal_step(f,t,y,h) = implicit(TRAP,f,t,y,h)
gauss_legendre4_step(f,t,y,h) = implicit(GL,f,t,y,h)
radau_iia3_step(f,t,y,h) = implicit(RADAU,f,t,y,h)
bdf2_step(f,t,y,h,previous) = implicit(BDF,f,t,y,h,previous)

end
