"""Independent exact binomial and factorial references plus high-precision Laplace check."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import perturbation_asymptotics as runtime
import sympy as s
import mpmath as mp
from itertools import product
D=256*8**5
def avoided(gap,i,n):
    t=s.Rational(i,8)
    c=[s.binomial(s.Rational(1,2),j) for j in range(n+2)]
    # Explicit polynomial expansion independently derived via symbolic coefficients.
    terms=[int(D*c[j]*t**j) for j in range(n+1)]
    total=sum(terms);next_term=int(D*c[-1]*t**(n+1));lo=min(total,total+next_term);hi=max(total,total+next_term)
    radicand=(1+t)*D**2
    assert lo>0 and lo**2<=radicand<=hi**2
    # Characteristic polynomial for the two-level Hamiltonian after normalization.
    H=s.Matrix([[gap,gap*s.sqrt(t)],[gap*s.sqrt(t),-gap]])
    assert H.trace()==0 and H.det()==-gap**2*(1+t)
    return dict(coefficientDenominator=256,coefficients=[int(256*z) for z in c],denominator=D,terms=terms,sum=total,next=next_term,lower=lo,upper=hi,residualNumerator=int(total**2-radicand),residualDenominator=D**2,positiveLevelLower=gap*lo,positiveLevelUpper=gap*hi)
def laplace(x,n):
    rows=[]
    for j in range(n+1):
        den=x**j;total=sum((-1)**k*int(s.factorial(k))*x**(j-k) for k in range(j));fact=int(s.factorial(j));sign=(-1)**j
        rows.append([j,den,total,fact,sign])
    _,den,total,fact,sign=rows[-1];next_term=sign*fact
    lo=min(total,total+next_term);hi=max(total,total+next_term)
    with mp.workdps(90):
        ref=mp.mpf(x)*mp.exp(x)*mp.e1(x)
        assert mp.mpf(lo)/den<=ref<=mp.mpf(hi)/den
    return dict(rows=rows,denominator=den,sum=total,next=next_term,lower=lo,upper=hi,nextRatioNumerator=n+1,nextRatioDenominator=x)
def csv(xs):return ','.join(map(str,xs))
def generate():
    lines=[];a_count=l_count=0
    for g,i,n in product(range(1,17),range(9),range(5)):
        ref=avoided(g,i,n);assert runtime.avoided_crossing_certificate(g,i,n)==ref;a_count+=1
        if g in [1,16] or (g==8 and i in [0,1,7,8]):
            scalars=[ref[k] for k in ('coefficientDenominator','denominator','sum','next','lower','upper','residualNumerator','residualDenominator','positiveLevelLower','positiveLevelUpper')]
            lines.append('|'.join(['A',csv([g,i,n]),csv(ref['coefficients']),csv(ref['terms']),csv(scalars)]))
    for x,n in product(range(1,33),range(9)):
        ref=laplace(x,n);assert runtime.laplace_endpoint_certificate(x,n)==ref;l_count+=1
        if x in [1,2,3,4,8,16,31,32] or n in [0,8]:
            scalars=[ref[k] for k in ('denominator','sum','next','lower','upper','nextRatioNumerator','nextRatioDenominator')]
            lines.append('|'.join(['L',csv([x,n]),csv([v for row in ref['rows'] for v in row]),csv(scalars)]))
    print('independent SymPy exact + mpmath endpoint checks:',a_count,l_count,'shared fixtures:',len(lines))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':
    Path('tests/fixtures/perturbation-asymptotics.txt').write_text(generate())
