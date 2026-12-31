module AnalysisCertificates
export sequence_witness, check_sequence_witness, quadratic_delta, pointwise_power_witness,
       nonuniform_power_witness, polynomial_inner_product_scaled, finite_legendre_projection,
       check_quadratic_delta, check_pointwise_power_witness
const QMAX=10^6
const NMAX=10^12
const D=big(2520)
const BASIS=[[1,0,0,0,0],[-1,2,0,0,0],[1,-6,6,0,0],[-1,12,-30,20,0],[1,-20,90,-140,70]]
integer(x,lo,hi)=(x isa Integer && !(x isa Bool) && lo<=x<=hi) ? big(x) : throw(ArgumentError("integer outside supported bounds"))
tolerance(p,q)=(integer(p,1,QMAX),integer(q,1,QMAX))
kind_check(kind)=kind in ("reciprocal","half-geometric") || throw(ArgumentError("unknown sequence"))
accepted(kind,p,q,n)=kind=="reciprocal" ? p*(n+1)>q : n>=20 || p*big(2)^n>q
function sequence_witness(kind,p,q)
    kind_check(kind);p,q=tolerance(p,q)
    kind=="reciprocal" && return div(q,p)
    n=0
    while !accepted(kind,p,q,n);n+=1;end
    big(n)
end
function check_sequence_witness(kind,p,q,n)
    kind_check(kind);p,q=tolerance(p,q)
    accepted(kind,p,q,integer(n,0,NMAX))
end
function quadratic_delta(a,b,c,p,q)
    a,b,c=map(x->integer(x,-1000,1000),(a,b,c));p,q=tolerance(p,q)
    L=abs(a)*(2*abs(c)+1)+abs(b);den=q*(L+1)
    p>=den ? (big(1),big(1)) : (p,den)
end
function pointwise_power_witness(a,b,p,q)
    b=integer(b,1,QMAX);a=integer(a,0,b);p,q=tolerance(p,q)
    a==b && return (1,big(0))
    (0,cld(b*q,(b-a)*p))
end
function nonuniform_power_witness(n)
    n=integer(n,1,QMAX);((2*n-1,2*n),(big(1),big(2)))
end
function coefficients(v)
    v isa AbstractVector && 1<=length(v)<=5 || throw(ArgumentError("one to five integer coefficients"))
    vcat([integer(x,-1000,1000) for x in v],zeros(BigInt,5-length(v)))
end
dot_scaled(a,b)=sum(a[i]*b[j]*div(D,i+j-1) for i in 1:5,j in 1:5)
polynomial_inner_product_scaled(a,b)=dot_scaled(coefficients(a),coefficients(b))
function finite_legendre_projection(a,count)
    a=coefficients(a);m=Int(integer(count,0,5))
    c=[(2*k-1)*dot_scaled(a,BASIS[k]) for k in 1:m]
    p=[sum((c[k]*BASIS[k][i] for k in 1:m);init=big(0)) for i in 1:5]
    r=D.*a.-p
    (scale=D,basisCoefficientsScaled=c,projectedScaled=p,residualScaled=r,
     normSquaredScaled=D*D*dot_scaled(a,a),projectionNormSquaredScaled=dot_scaled(p,p),
     residualNormSquaredScaled=dot_scaled(r,r),residualInnerProductsScaled=[dot_scaled(r,b) for b in BASIS[1:m]])
end
function check_quadratic_delta(a,b,c,p,q,num,den)
    a,b,c=map(x->integer(x,-1000,1000),(a,b,c));p,q=tolerance(p,q)
    num,den=integer(num,1,10^13),integer(den,1,10^13)
    L=abs(a)*(2*abs(c)+1)+abs(b)
    num<=den && q*L*num<=p*den
end
function check_pointwise_power_witness(a,b,p,q,n)
    b=integer(b,1,QMAX);a=integer(a,0,b);p,q=tolerance(p,q);n=integer(n,0,NMAX)
    a==b || q*b<p*(b+n*(b-a))
end

end
