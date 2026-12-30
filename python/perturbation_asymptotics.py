"""Exact bounded integer reference series certificates."""
D=256*8**5
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def avoided_crossing_certificate(gap,i,order):
    gap=integer(gap,1,16);i=integer(i,0,8);order=integer(order,0,4)
    coefficients=[256];terms=[];c=256;total=0;next_term=0
    for j in range(order+2):
        if j:
            n=c*(3-2*j);d=2*j
            if n%d:raise ArithmeticError("coefficient certificate")
            c=n//d;coefficients.append(c)
        term=c*i**j*8**(5-j)
        if j<=order:terms.append(term);total+=term
        else:next_term=term
    lo=min(total,total+next_term);hi=max(total,total+next_term);radicand=(8+i)*(D*D//8);residual=total*total-radicand
    if lo<=0 or lo*lo>radicand or hi*hi<radicand:raise ArithmeticError("square-root enclosure")
    return dict(coefficientDenominator=256,coefficients=coefficients,denominator=D,terms=terms,sum=total,next=next_term,lower=lo,upper=hi,residualNumerator=residual,residualDenominator=D*D,positiveLevelLower=gap*lo,positiveLevelUpper=gap*hi)
def laplace_endpoint_certificate(x,n):
    x=integer(x,1,32);n=integer(n,0,8)
    den,total,fact,sign=1,0,1,1;rows=[[0,den,total,fact,sign]]
    for j in range(n):
        total=x*(total+sign*fact);den*=x;fact*=j+1;sign=-sign
        rows.append([j+1,den,total,fact,sign])
    next_term=sign*fact;lo=min(total,total+next_term);hi=max(total,total+next_term)
    return dict(rows=rows,denominator=den,sum=total,next=next_term,lower=lo,upper=hi,nextRatioNumerator=n+1,nextRatioDenominator=x)
