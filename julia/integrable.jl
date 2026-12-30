module Integrable
export toda_lax,kdv_soliton
integer(x,cap)=x isa Integer && !(x isa Bool) && -cap<=x<=cap
vecok(a,n)=a isa Union{AbstractVector,Tuple} && length(a)==n && all(x->integer(x,100),a)
function toda_lax(a,b,scale)
    b isa Union{AbstractVector,Tuple} && 2<=length(b)<=4 && vecok(b,length(b)) && vecok(a,length(b)-1) && integer(scale,100) && scale>0 || throw(ArgumentError("bad Toda coordinates"))
    a,b,scale=Int64[x for x in a],Int64[x for x in b],Int64(scale);n=length(b)
    L=[i==j ? b[i] : abs(i-j)==1 ? a[min(i,j)] : 0 for i in 1:n,j in 1:n]
    B=[j==i+1 ? a[i] : i==j+1 ? -a[j] : 0 for i in 1:n,j in 1:n]
    Ldot=B*L-L*B;aDot=[Ldot[i,i+1] for i in 1:n-1];bDot=[Ldot[i,i] for i in 1:n]
    P=[Int64(i==j) for i in 1:n,j in 1:n];moments=Vector{Int64}[]
    traceM(A)=sum(A[i,i] for i in 1:n)
    for m in 1:n
        Q=P*L;push!(moments,[m,traceM(Q),scale^m,m*traceM(P*Ldot),scale^(m+1)]);P=Q
    end
    old,cur,oldDot,curDot=1,b[1],0,bDot[1]
    for i in 2:n
        nxt=b[i]*cur-a[i-1]^2*old;nxtDot=bDot[i]*cur+b[i]*curDot-2*a[i-1]*aDot[i-1]*old-a[i-1]^2*oldDot
        old,cur,oldDot,curDot=cur,nxt,curDot,nxtDot
    end
    rows(A)=[collect(A[i,:]) for i in 1:n]
    (;L=rows(L),B=rows(B),Ldot=rows(Ldot),aDot,bDot,scale,derivativeScale=scale^2,moments,determinant=[cur,scale^n,curDot,scale^(n+1)])
end
function kdv_soliton(p,q,s)
    all(x->integer(x,20),(p,q,s)) && p>0 && s>0 || throw(ArgumentError("bad KdV tanh-coordinate"))
    p,q,s=Int64(p),Int64(q),Int64(s)
    -s<=q<=s || throw(ArgumentError("bad KdV tanh-coordinate"))
    z=q*q;w=s*s-z;p5=p^5
    u=2*p*p*w;ux=-4*p^3*q*w;uxx=-4*p^4*w*(s*s-3*z);ut=16*p5*q*w;uxxx=16*p5*q*w*(2*s*s-3*z);nonlinear=-48*p5*q*w*w
    (;u=[u,s^4],ux=[ux,s^6],uxx=[uxx,s^8],uxxx=[uxxx,s^10],ut=[ut,s^8],nonlinear=[nonlinear,s^10],residual=[ut*s*s+uxxx+nonlinear,s^10],speed=[4*p*p,s*s],mass=[4*p,s],l2=[16*p^3,3*s^3],hamiltonian=[-32*p5,5*s^5])
end
end
