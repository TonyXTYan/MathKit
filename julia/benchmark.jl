"""Fixed-grid solver comparisons and stability probes. See docs/benchmark.md."""
module SolverBenchmark
export stability_response, convergence_order, symplectic_defect, benchmark_solver

function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) || throw(ArgumentError("Expected a finite number"))
    Float64(x)
end
function vector(x, n=nothing)
    x isa AbstractVector && !isempty(x) && (isnothing(n) || length(x) == n) ||
        throw(ArgumentError("Invalid vector dimension"))
    finite.(x)
end
magnitude(x) = finite(foldl(hypot, x; init=0.0))

function stability_response(step, re, im=0)
    re, im = finite(re), finite(im)
    f(t, y) = [re*y[1]-im*y[2], im*y[1]+re*y[2]]
    x, y = vector(step(f, 0.0, [1.0, 0.0], 1.0), 2)
    (real=x, imag=y, gain=finite(hypot(x,y)))
end

function convergence_order(coarse, fine, ratio=2)
    a, b, r = finite(coarse), finite(fine), finite(ratio)
    min(a, b) > 0 && r > 1 || throw(ArgumentError("Expected positive errors and refinement ratio > 1"))
    (log(a)-log(b))/log(r)
end

function symplectic_defect(matrix)
    matrix isa AbstractMatrix || throw(ArgumentError("Expected a matrix"))
    n, m = size(matrix)
    n == m && n > 0 && iseven(n) || throw(ArgumentError("Expected square matrix of even order"))
    a, d, err = finite.(matrix), n ÷ 2, 0.0
    for i in 1:n, j in i+1:n
        value = sum(a[k,i]*a[d+k,j] - a[d+k,i]*a[k,j] for k in 1:d)
        err = hypot(err, value - (j == i+d))
    end
    finite(sqrt(2.0)*err)
end

function benchmark_solver(step, f, t, y, target, steps, exact; observe=nothing, reverse=false)
    steps isa Integer && !(steps isa Bool) && steps > 0 && reverse isa Bool ||
        throw(ArgumentError("Invalid step count or reverse flag"))
    t, target = finite(t), finite(target)
    h = finite((target-t)/steps)
    t+h != t && target-h != target || throw(ArgumentError("Unresolvable time step"))
    initial = vector(y)
    n = length(initial)
    reference = vector(exact,n)
    base = isnothing(observe) ? Float64[] : vector(observe(copy(initial)))
    drift = zeros(length(base))
    evaluations = 0
    function counted(s, x)
        evaluations += 1
        vector(f(finite(s),vector(x,n)),n)
    end
    state = copy(initial)
    start = time_ns()
    for i in 0:steps-1
        state = vector(step(counted,finite(t+i*h),state,h),n)
        if !isempty(base)
            values = vector(observe(copy(state)),length(base))
            drift = max.(drift,finite.(abs.(values .- base)))
        end
    end
    seconds = (time_ns()-start)*1e-9
    err, scale = magnitude(state-reference), magnitude(reference)
    backward = nothing
    if reverse
        back = copy(state)
        for i in 0:steps-1
            back = vector(step(f,finite(target-i*h),back,-h),n)
        end
        backward = magnitude(back-initial)
    end
    (state=state,error=err,relative_error=scale == 0 ? nothing : finite(err/scale),
     peak_drift=drift,evaluations=evaluations,seconds=seconds,reverse_error=backward)
end
end
