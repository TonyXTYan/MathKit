module MPSMPO
include("complex_schmidt.jl")
using .ComplexSchmidt: complex_schmidt
export mps_mpo_exact
seq(x)=(x isa AbstractVector||x isa Tuple) ? x : throw(ArgumentError("expected sequence"))
function integer(v,lo,hi)
    v isa Integer && !(v isa Bool) && lo<=v<=hi||throw(ArgumentError("bounded integer required"))
    Int(v)
end
pair(z)=[real(z),imag(z)]
function readchain(chain,p)
    2<=length(seq(chain))<=4||throw(ArgumentError("chain length"))
    out=Tuple{Int,Int,Vector{Complex{Int}}}[];prev=1
    for (i,s) in enumerate(chain)
        length(seq(s))==3||throw(ArgumentError("site tuple"))
        l=integer(s[1],1,2);r=integer(s[2],1,2)
        l==prev&&(i!=length(chain)||r==1)||throw(ArgumentError("open bond mismatch"));prev=r
        length(seq(s[3]))==l*p*r||throw(ArgumentError("site entries shape"))
        z=Complex{Int}[]
        for v in s[3];length(seq(v))==2||throw(ArgumentError("Gaussian pair"));push!(z,complex(integer(v[1],-2,2),integer(v[2],-2,2)));end
        push!(out,(l,r,z))
    end
    out
end
at(s,p,l,k,r)=s[3][(l*p+k)*s[2]+r+1]
function contract(chain,p,physical)
    v=Complex{Int}[1]
    for (s,k) in zip(chain,physical)
        v=[sum(v[l+1]*at(s,p,l,k,r) for l in 0:s[1]-1) for r in 0:s[2]-1]
    end
    v[1]
end
countsites(chain)=sum(s[1]*s[2] for s in chain)
function rational(n,d);g=gcd(n,d);[n÷g,d÷g];end
function mps_mpo_exact(mps,mpo)
    M=readchain(mps,2);O=readchain(mpo,4);n=length(M);length(O)==n||throw(ArgumentError("chain lengths differ"));d=2^n
    basis=[[(a>>(n-i-1))&1 for i in 0:n-1] for a in 0:d-1]
    psi=[contract(M,2,p) for p in basis]
    dense=[[contract(O,4,[2*u+v for (u,v) in zip(p,q)]) for q in basis] for p in basis]
    applied=Tuple{Int,Int,Vector{Complex{Int}}}[]
    for (m,o) in zip(M,O)
        l=o[1]*m[1];r=o[2]*m[2]
        z=[sum(at(o,4,a÷m[1],2*t+u,b÷m[2])*at(m,2,a%m[1],u,b%m[2]) for u in 0:1) for a in 0:l-1 for t in 0:1 for b in 0:r-1]
        push!(applied,(l,r,z))
    end
    result=[contract(applied,2,p) for p in basis];denseResult=[sum(z*x for (z,x) in zip(row,psi)) for row in dense];result==denseResult||error("exact product mismatch")
    ns=sum(abs2,psi);e=sum(conj(z)*v for (z,v) in zip(psi,result));herm=all(dense[i][j]==conj(dense[j][i]) for i in 1:d,j in 1:d)
    herm&&imag(e)!=0&&error("Hermitian expectation mismatch")
    schmidt=nothing;status="zero-state"
    if ns!=0
        if any(z->abs(real(z))>16||abs(imag(z))>16,psi);status="parent-component-cap"
        else
            v=complex_schmidt([pair(psi[(i-1)*(d÷2)+j]) for i in 1:2,j in 1:d÷2]);schmidt=(rank=v.rank,normSquared=v.normSquared,determinantNumerator=v.determinantNumerator,probabilities=v.probabilities);status="available"
        end
    end
    (;sites=n,dimension=d,amplitudes=pair.(psi),denseOperator=[pair.(row) for row in dense],appliedSites=[[l,r,pair.(z)] for (l,r,z) in applied],appliedAmplitudes=pair.(result),denseApplied=pair.(denseResult),normSquared=ns,expectation=pair(e),normalizedExpectation=ns==0 ? nothing : [rational(v,ns) for v in pair(e)],hermitian=herm,schmidtStatus=status,schmidt,complexProductCounts=(mps=d*countsites(M),mpo=d*d*countsites(O),localProduct=4*countsites(applied),applied=d*countsites(applied),denseApply=d*d,expectation=d))
end
end
