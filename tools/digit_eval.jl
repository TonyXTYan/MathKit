include("../julia/digits.jl")
using .Digits
using Statistics
function main()
    m=parse_digit_model(read(ARGS[1],String));data=Tuple{Vector{Float64},Int}[]
    for line in eachline(stdin)
        a=split(line,',');length(a)==65&&all(s->occursin(r"^[0-9]{1,2}$",s),a)||error("row")
        v=parse.(Int,a);0<=v[end]<=9||error("label");push!(data,(normalize_digit_pixels(v[1:64]),v[end]))
    end
    run()=[begin f=digit_forward(m,x);[f.prediction,-f.logProbabilities[y+1],f.probabilities...] end for (x,y) in data]
    if "--bench" in ARGS
        base=run();times=Float64[];r=base
        for _=1:3
            push!(times,1000*@elapsed r=run());r==base||error("replay mismatch")
        end
        println(stderr,"median_ms=",median(times))
    else
        r=run()
    end
    for a in r;println(join(a,'\t'));end
end
main()
