module NumberTheoryLattices
export continued_fraction, reduce_lattice
intok(x,cap)=x isa Integer && !(x isa Bool) && -cap<=x<=cap
function continued_fraction(a,b)
    intok(a,10^6) && intok(b,10^6) && b>0 || throw(ArgumentError("bad rational"))
    a,b=Int64(a),Int64(b);n,d=a,b;p0,p1,q0,q1=0,1,1,0;rows=Vector{Int64}[]
    while d!=0
        k,r=fldmod(n,d);p,q=k*p1+p0,k*q1+q0
        push!(rows,[k,p,q,abs(a*q-b*p),b*q]);n,d,p0,p1,q0,q1=d,r,p1,p,q1,q
    end
    rows
end
det(a,b)=a[1]*b[2]-a[2]*b[1]
dot(a,b)=a[1]*b[1]+a[2]*b[2]
norm(a)=dot(a,a)
valid(a)=a isa Union{AbstractVector,Tuple} && length(a)==2 && all(x->intok(x,10000),a)
function reduce_lattice(a,b)
    valid(a) && valid(b) || throw(ArgumentError("bad lattice coordinates"))
    a,b=Int64[x for x in a],Int64[x for x in b];dd=det(a,b);dd!=0 || throw(ArgumentError("dependent basis"))
    u,v=copy(a),copy(b)
    for steps in 0:128
        if norm(v)<norm(u);u,v=v,u;end
        s,d=norm(u),dot(u,v)
        if 2*abs(d)<=s
            coeff(w)=[det(w,b)÷dd,det(a,w)÷dd];D=det(u,v);sg=sign(D)
            return (;basis=[u,v],transform=[coeff(u),coeff(v)],determinant=D,reciprocalNumerators=[[sg*v[2],-sg*v[1]],[-sg*u[2],sg*u[1]]],reciprocalDenominator=abs(D),steps)
        end
        steps==128 && break
        k=fld(2*d+s,2*s);w=v-k*u
        norm(w)<norm(v) || throw(ArgumentError("non-decreasing Gauss step"))
        v=w
    end
    throw(ArgumentError("Gauss step budget exhausted"))
end
end
