module PerturbationAsymptotics
export avoided_crossing_certificate,laplace_endpoint_certificate
const D=Int64(256*8^5)
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function avoided_crossing_certificate(gap,i,order)
    gap=integer(gap,1,16);i=integer(i,0,8);order=integer(order,0,4)
    c=256;coefficients=Int64[256];terms=Int64[];total=0;next=0
    for j in 0:order+1
        if j!=0
            n=c*(3-2*j);d=2*j
            n%d==0 || error("coefficient certificate")
            c=div(n,d);push!(coefficients,c)
        end
        term=c*i^j*8^(5-j)
        if j<=order
            push!(terms,term);total+=term
        else
            next=term
        end
    end
    lo=min(total,total+next);hi=max(total,total+next);radicand=(8+i)*div(D*D,8);residual=total*total-radicand
    lo>0 && lo*lo<=radicand<=hi*hi || error("square-root enclosure")
    (coefficientDenominator=256,coefficients=coefficients,denominator=D,terms=terms,sum=total,next=next,lower=lo,upper=hi,residualNumerator=residual,residualDenominator=D*D,positiveLevelLower=gap*lo,positiveLevelUpper=gap*hi)
end
function laplace_endpoint_certificate(x,n)
    x=integer(x,1,32);n=integer(n,0,8)
    den,total,fact,sign=1,0,1,1;rows=[[0,den,total,fact,sign]]
    for j in 0:n-1
        total=x*(total+sign*fact);den*=x;fact*=j+1;sign=-sign
        push!(rows,[j+1,den,total,fact,sign])
    end
    next=sign*fact
    (rows=rows,denominator=den,sum=total,next=next,lower=min(total,total+next),upper=max(total,total+next),nextRatioNumerator=n+1,nextRatioDenominator=x)
end
end
