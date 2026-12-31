"""Bounded exact scalar LQR, actual parent SPD solve and certified cost identities."""
from .bayes_feature_gp import F,A,B,M,D,_int,_seq,exact_spd_conditioning_solve

def scalar_lqr_exact(a,b,q,q_terminal,r,x0,candidate):
    a=_int(a,-2,2);b=_int(b,-2,2);q=_int(q,0,4);q_terminal=_int(q_terminal,1,4);r=_int(r,1,4);x0=_int(x0,-8,8)
    n=len(_seq(candidate))
    if not 1<=n<=4:raise ValueError("invalid horizon")
    U=[F(_int(v,-8,8)) for v in candidate]
    aa,bb,qq,qt,rr,x0f=map(F,(a,b,q,q_terminal,r,x0))
    def total(xs):
        v=F(0)
        for x in xs:v=A(v,x)
        return v
    def sq(x):return M(x,x)
    def neg(x):return B(F(0),x)
    c=[a**i*x0 for i in range(n+1)]
    G=[[b*a**(i-j-1) if j<i else 0 for j in range(n)] for i in range(n+1)]
    w=[q]*n+[q_terminal]
    H=[[sum(w[i]*G[i][j]*G[i][k] for i in range(n+1))+(r if j==k else 0) for k in range(n)] for j in range(n)]
    g=[sum(w[i]*G[i][j]*c[i] for i in range(n+1)) for j in range(n)]
    parent=exact_spd_conditioning_solve(H,[-v for v in g])
    P=[F(0)]*n+[qt];dd=[None]*n;K=[None]*n
    for i in reversed(range(n)):
        dd[i]=A(rr,M(sq(bb),P[i+1]));K[i]=D(M(M(aa,bb),P[i+1]),dd[i]);P[i]=A(qq,D(M(M(sq(aa),rr),P[i+1]),dd[i]))
    xs=[x0f];us=[]
    for k in K:
        u=neg(M(k,xs[-1]));us.append(u);xs.append(A(M(aa,xs[-1]),M(bb,u)))
    if us!=parent['solution']:raise ArithmeticError("Riccati/condensed mismatch")
    xc=[x0f]
    for u in U:xc.append(A(M(aa,xc[-1]),M(bb,u)))
    lam=[None]*n+[M(qt,xc[-1])];grad=[None]*n
    for i in reversed(range(n)):
        grad[i]=A(M(rr,U[i]),M(bb,lam[i+1]));lam[i]=A(M(qq,xc[i]),M(aa,lam[i+1]))
    cg=[A(F(g[i]),total(M(F(v),u) for v,u in zip(row,U))) for i,row in enumerate(H)]
    if grad!=cg:raise ArithmeticError("adjoint/condensed mismatch")
    def cost(x,u):return D(A(total(A(M(qq,sq(x[i])),M(rr,sq(v))) for i,v in enumerate(u)),M(qt,sq(x[n]))),F(2))
    optimum=cost(xs,us);candidate_cost=cost(xc,U);gap=B(candidate_cost,optimum)
    bellman=[D(M(dd[i],sq(A(u,M(K[i],xc[i])))),F(2)) for i,u in enumerate(U)]
    diff=[B(u,v) for u,v in zip(U,us)]
    quadratic_gap=D(total(M(diff[i],total(M(F(v),d) for v,d in zip(row,diff))) for i,row in enumerate(H)),F(2))
    if optimum!=D(M(P[0],sq(x0f)),F(2)) or gap!=total(bellman) or gap!=quadratic_gap:raise ArithmeticError("exact gap mismatch")
    return dict(horizon=n,H=H,g=g,P=P,D=dd,K=K,optimalControls=us,optimalStates=xs,candidateStates=xc,gradient=grad,optimalCost=optimum,candidateCost=candidate_cost,gap=gap,bellman=bellman,quadraticGap=quadratic_gap)|{"lambda":lam}
