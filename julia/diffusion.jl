"""Centred periodic diffusion with constant scalar diffusivity. See docs/diffusion.md."""
module Diffusion

export periodic_diffusion, diffusion_gain

function scale(x; positive=false)
    x isa Real && !(x isa Bool) || throw(ArgumentError("Expected a real number"))
    y = Float64(x)
    isfinite(y) && (positive ? y > 0 : y >= 0) || throw(ArgumentError("Invalid diffusion scale"))
    y
end

vector(x) = x isa AbstractVector || x isa Tuple
index(k) = k isa Integer && !(k isa Bool)

"""Decay spectrum and forward Euler step limit. Fourier mode indices start at zero."""
function periodic_diffusion(shape, spacing, diffusivity)
    d = scale(diffusivity; positive=true)
    vector(shape) && !isempty(shape) && vector(spacing) && length(spacing) == length(shape) ||
        throw(ArgumentError("Specify one spacing per periodic axis"))
    all(n -> index(n) && 2 <= n < 2^53, shape) || throw(ArgumentError("Invalid cell count"))
    sizes = Int64[n for n in shape]
    widths = [scale(h; positive=true) for h in spacing]
    weights = [scale(d/h/h; positive=true) for h in widths]

    function rate(mode)
        vector(mode) && length(mode) == length(sizes) || throw(ArgumentError("Wrong mode dimension"))
        total = 0.0
        for (k, n, w) in zip(mode, sizes, weights)
            index(k) && 0 <= k < n || throw(ArgumentError("Mode outside the grid"))
            if k > 0
                folded = min(Int64(k), n-Int64(k))
                total += scale(w * (4 * sinpi(folded/n)^2); positive=true)
            end
        end
        scale(total)
    end
    fastest = sizes .÷ 2
    maximum_rate = rate(fastest)
    (rate=rate, fastest=fastest, max_rate=maximum_rate, max_step=scale(2/maximum_rate; positive=true))
end

"""Signed Fourier amplitude multiplier for one Euler step."""
diffusion_gain(rate, step) = 1 - scale(scale(rate) * scale(step))

end
