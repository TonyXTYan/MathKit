module ExactHodgeStar
include("grassmann_koszul.jl")
using .GrassmannKoszul
export hodge_star,hodge_metric_pairing,hodge_four_decompose
bounded(x,a,b)=x isa Integer&&!(x isa Bool)&&a<=x<=b ? Int64(x) : throw(ArgumentError("bounded integer"))
function unit(x)
    x=bounded(x,-1,1);x!=0||throw(ArgumentError("signature/orientation +/-1"));x
end
seq(x)=x isa AbstractVector||x isa Tuple
function setup(signature,orientation,grade)
    seq(signature)&&1<=length(signature)<=4||throw(ArgumentError("dimension 1..4"))
    sig=Int64[unit(x) for x in signature];d=length(sig);n=1<<d;o=unit(orientation);k=Int(bounded(grade,0,d));q=count(x->x<0,sig)
    basis=NamedTuple[]
    for m in 0:n-1
        count_ones(m)==k||continue
        complement=(n-1)⊻m;metric=Int64(1);inversions=0
        for i in 0:d-1
            if m&(1<<i)!=0
                metric*=sig[i+1]
                for j in 0:i-1;complement&(1<<j)!=0&&(inversions+=1);end
            end
        end
        push!(basis,(;mask=m,complement,sign=o*metric*(isodd(inversions) ? -1 : 1),metricSign=metric))
    end
    (;sig,d,n,o,k,q,basis,sign=isodd(k*(d-k)+q) ? -1 : 1)
end
function coefficients(a,g)
    seq(a)&&length(a)==g.n||throw(ArgumentError("full blade mask vector"))
    r=Int64[bounded(x,-16,16) for x in a];any(m->r[m+1]!=0&&count_ones(m)!=g.k,0:g.n-1)&&throw(ArgumentError("inhomogeneous grade"));r
end
function apply_star(a,g)
    out=zeros(Int64,g.n)
    for b in g.basis;out[b.complement+1]=a[b.mask+1]*b.sign;end
    out
end
inner(a,b,g)=sum((z.metricSign*a[z.mask+1]*b[z.mask+1] for z in g.basis);init=Int64(0))
function hodge_star(signature,orientation,grade,coeff)
    g=setup(signature,orientation,grade);a=coefficients(coeff,g);dual=setup(g.sig,g.o,g.d-g.k);star=apply_star(a,g);starSquared=apply_star(star,dual)
    starSquared==g.sign.*a||error("Hodge square invariant")
    (;star,starSquared,starSquaredSign=g.sign,grade=g.k,dualGrade=g.d-g.k,negativeDirections=g.q,basis=g.basis,certificateValid=true)
end
function hodge_metric_pairing(signature,orientation,grade,left,right)
    g=setup(signature,orientation,grade);a,b=coefficients(left,g),coefficients(right,g);starRight=apply_star(b,g);metricInner=inner(a,b,g)
    wedgeProduct=grassmann_algebra(zeros(Int64,g.d),a,starRight).product;wedgeTop=last(wedgeProduct);expectedTop=g.o*metricInner
    wedgeTop==expectedTop&&all(iszero,wedgeProduct[1:end-1])||error("metric wedge-star invariant")
    (;metricInner,wedgeTop,expectedTop,wedgeProduct,starRight,certificateValid=true)
end
function hodge_four_decompose(orientation,coeff)
    g=setup(ones(Int64,4),orientation,2);a=coefficients(coeff,g);star=apply_star(a,g);selfDualNumerator=a+star;antiSelfDualNumerator=a-star
    selfStar=apply_star(selfDualNumerator,g);antiStar=apply_star(antiSelfDualNumerator,g);dotNumerators=inner(selfDualNumerator,antiSelfDualNumerator,g);normSquared=inner(a,a,g);selfNormNumerator=inner(selfDualNumerator,selfDualNumerator,g);antiNormNumerator=inner(antiSelfDualNumerator,antiSelfDualNumerator,g)
    selfStar==selfDualNumerator&&antiStar==-antiSelfDualNumerator&&selfDualNumerator+antiSelfDualNumerator==2a&&dotNumerators==0&&selfNormNumerator+antiNormNumerator==4normSquared||error("duality invariant")
    (;star,selfDualNumerator,antiSelfDualNumerator,denominator=2,selfStar,antiStar,dotNumerators,normSquared,selfNormNumerator,antiNormNumerator,normDenominator=4,certificateValid=true)
end
end
