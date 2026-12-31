module FiniteRankOperators
export finite_rank_operator
const D=Int128(45045);const D2=D*D;const D3=D2*D
function bounded_int(x,a,b)
    x isa Integer && !(x isa Bool) && a<=x<=b || throw(ArgumentError("bounded integer"))
    Int128(x)
end
function vec(v,n)
    v isa AbstractVector && length(v)==n || throw(ArgumentError("matching vector"))
    Int128[bounded_int(x,-1000,1000) for x in v]
end
q(a,b=Int128(1))=let g=gcd(a,b);(a÷g,b÷g) end
apply(C,f,w)=[sum(r.*f.*w) for r in C]
wnorm(v,w)=sum(v.*v.*w)
inner(a,b,w)=sum(a.*b.*w)
hs(C,w)=sum(w[i]*w[j]*C[i][j]^2 for i in eachindex(C),j in eachindex(w))
function mismatch(C)
    for i in eachindex(C),j in i+1:length(C)
        C[i][j]!=C[j][i] && return [i-1,j-1]
    end
    nothing
end
truncate(C,m)=[[i<=m&&j<=m ? c : Int128(0) for (j,c) in enumerate(r)] for (i,r) in enumerate(C)]
subtract(A,B)=[a.-b for (a,b) in zip(A,B)]
function row_checks(C,f,w,a,nf)
    out=Int128[]
    for (i,r) in enumerate(C)
        cross=Int128(0)
        for j in eachindex(r),k in j+1:length(r)
            z=r[j]*f[k]-r[k]*f[j];cross+=w[j]*w[k]*z*z
        end
        slack=wnorm(r,w)*nf-a[i]^2
        slack>=0 && slack==cross || throw(ArgumentError("Cauchy certificate failure"))
        push!(out,cross)
    end
    out
end
function finite_rank_operator(C,f,g,retained)
    C isa AbstractVector || throw(ArgumentError("square kernel"))
    n=Int(bounded_int(length(C),1,8));retained=Int(bounded_int(retained,0,n));A=[vec(r,n) for r in C];f=vec(f,n);g=vec(g,n)
    w=[D÷(2i-1) for i in 1:n];B=[[r[i] for r in A] for i in 1:n];T=truncate(A,retained);R=subtract(A,T)
    af,ag,tf,rf=apply(A,f,w),apply(B,g,w),apply(T,f,w),apply(R,f,w);nf,ng=wnorm(f,w),wnorm(g,w)
    lhs,rhs=inner(g,af,w),inner(ag,f,w);ha,ht,hr=hs(A,w),hs(T,w),hs(R,w);na,nr=wnorm(af,w),wnorm(rf,w)
    rows,rrows=row_checks(A,f,w,af,nf),row_checks(R,f,w,rf,nf);sa,sr=ha*nf-na,hr*nf-nr
    truncation=[hs(subtract(A,truncate(A,m)),w) for m in 0:n]
    lhs==rhs && ha==ht+hr && af==tf.+rf && sa==sum(rows.*w) && sr==sum(rrows.*w) && all(diff(truncation).<=0) && truncation[end]==0 || throw(ArgumentError("operator certificate failure"))
    d=mismatch(A);td=mismatch(T)
    (;dimension=n,basis="shifted-legendre-L2-0-1",retained,weights=q.(w,D),inputNormSquared=q(nf,D),testNormSquared=q(ng,D),action=q.(af,D),adjointAction=q.(ag,D),
      retainedAction=q.(tf,D),residualAction=q.(rf,D),pairing=q(lhs,D2),adjointPairing=q(rhs,D2),selfAdjoint=d===nothing,selfAdjointMismatch=d,retainedSelfAdjoint=td===nothing,
      hilbertSchmidtSquared=q(ha,D2),retainedHilbertSchmidtSquared=q(ht,D2),residualHilbertSchmidtSquared=q(hr,D2),actionNormSquared=q(na,D3),residualActionNormSquared=q(nr,D3),
      actionBoundSquared=q(ha*nf,D3),residualBoundSquared=q(hr*nf,D3),actionBoundSlack=q(sa,D3),residualBoundSlack=q(sr,D3),rowCauchySlacks=q.(rows,D2),
      residualRowCauchySlacks=q.(rrows,D2),truncationResidualHilbertSchmidtSquared=q.(truncation,D2),certificateValid=true)
end
end
