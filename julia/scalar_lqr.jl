module ScalarLQR
include("bayes_feature_gp.jl")
using .BayesFeatureGP: F,A,B,M,D,integer,seq,exact_spd_conditioning_solve
export scalar_lqr_exact
function total(xs)
    v=F(0)
    for x in xs;v=A(v,x);end
    v
end
sq(x)=M(x,x)
neg(x)=B(F(0),x)
function scalar_lqr_exact(a,b,q,qt,r,x0,candidate)
    a=integer(a,-2,2);b=integer(b,-2,2);q=integer(q,0,4);qt=integer(qt,1,4);r=integer(r,1,4);x0=integer(x0,-8,8)
    n=length(seq(candidate));1<=n<=4||throw(ArgumentError("invalid horizon"))
    U=[F(integer(v,-8,8)) for v in candidate]
    aa,bb,qq,qtf,rr,x0f=F.((a,b,q,qt,r,x0))
    c=[a^i*x0 for i in 0:n];G=[[j<i ? b*a^(i-j-1) : 0 for j in 0:n-1] for i in 0:n];w=[fill(q,n);qt]
    H=[[sum(w[i]*G[i][j]*G[i][k] for i in 1:n+1)+(j==k ? r : 0) for k in 1:n] for j in 1:n]
    g=[sum(w[i]*G[i][j]*c[i] for i in 1:n+1) for j in 1:n]
    parent=exact_spd_conditioning_solve(H,-g)
    P=[F(0) for _ in 1:n+1];P[end]=qtf;dd=[F(0) for _ in 1:n];K=copy(dd)
    for i in n:-1:1
        dd[i]=A(rr,M(sq(bb),P[i+1]));K[i]=D(M(M(aa,bb),P[i+1]),dd[i]);P[i]=A(qq,D(M(M(sq(aa),rr),P[i+1]),dd[i]))
    end
    xs=[x0f];us=Vector{Int}[]
    for k in K;u=neg(M(k,xs[end]));push!(us,u);push!(xs,A(M(aa,xs[end]),M(bb,u)));end
    us==parent.solution||error("Riccati/condensed mismatch")
    xc=[x0f];for u in U;push!(xc,A(M(aa,xc[end]),M(bb,u)));end
    lam=[F(0) for _ in 1:n+1];lam[end]=M(qtf,xc[end]);grad=[F(0) for _ in 1:n]
    for i in n:-1:1;grad[i]=A(M(rr,U[i]),M(bb,lam[i+1]));lam[i]=A(M(qq,xc[i]),M(aa,lam[i+1]));end
    cg=[A(F(g[i]),total(M(F(v),u) for (v,u) in zip(row,U))) for (i,row) in enumerate(H)]
    grad==cg||error("adjoint/condensed mismatch")
    cost(x,u)=D(A(total(A(M(qq,sq(x[i])),M(rr,sq(v))) for (i,v) in enumerate(u)),M(qtf,sq(x[end]))),F(2))
    optimum=cost(xs,us);candidateCost=cost(xc,U);gap=B(candidateCost,optimum)
    bellman=[D(M(dd[i],sq(A(u,M(K[i],xc[i])))),F(2)) for (i,u) in enumerate(U)]
    diff=[B(u,v) for (u,v) in zip(U,us)]
    quadraticGap=D(total(M(diff[i],total(M(F(v),d) for (v,d) in zip(row,diff))) for (i,row) in enumerate(H)),F(2))
    optimum==D(M(P[1],sq(x0f)),F(2))&&gap==total(bellman)&&gap==quadraticGap||error("exact gap mismatch")
    (;horizon=n,H,g,P,D=dd,K,optimalControls=us,optimalStates=xs,candidateStates=xc,lambda=lam,gradient=grad,optimalCost=optimum,candidateCost,gap,bellman,quadraticGap)
end
end
