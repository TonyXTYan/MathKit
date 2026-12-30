module PivotedFactorizations
export pivoted_lu,pivoted_qr,solve_pivoted_lu,least_squares_qr,basis_projection
const EPS=eps(Float64);const MIN=floatmin(Float64)
function checked(x)
    isfinite(x)&&(x==0||abs(x)>=MIN) || throw(ArgumentError("unresolved arithmetic"))
    x+0.
end
function prodc(a,b)
    v=checked(a*b);a!=0&&b!=0&&v==0 && throw(ArgumentError("underflow product"));v
end
function divc(a,b)
    v=checked(a/b);a!=0&&v==0 && throw(ArgumentError("underflow division"));v
end
input(x)=x isa Union{Integer,AbstractFloat} && !(x isa Bool) && isfinite(x) && -1e100<=x<=1e100 && (x==0 || abs(Float64(x))>=1e-200)
arr(x)=x isa Union{AbstractVector,Tuple}
function normc(a)
    n=0.;for x in a;n=hypot(n,x);end;checked(n)
end
function dotc(a,b)
    s=c=0.
    for (x,y) in zip(a,b)
        v=prodc(x,y);t=checked(s+v);c=checked(c+(abs(s)>=abs(v) ? (s-t)+v : (v-t)+s));s=t
    end
    checked(s+c)
end
function dotmass(a,b)
    s=0.;for (x,y) in zip(a,b);s=checked(s+abs(prodc(x,y)));end;s
end
nearcancel(value,mass,n)=mass>0&&abs(value)<=8*max(1,n)*EPS*mass
mat(m,n,f)=[[f(i,j)+0. for j in 1:n] for i in 1:m]
col(A,j,start=1)=[r[j] for r in A[start:end]]
flat(A)=reduce(vcat,A)
function scale_array(a)
    all(input,a) || throw(ArgumentError("bad finite bounded input"))
    a=Float64[x for x in a];scale=maximum(abs,a;init=0.);scale==0&&(scale=1.)
    v=[divc(x,scale) for x in a];any(x->x!=0&&abs(x)<1e-100,v)&&throw(ArgumentError("unresolved input dynamic range"))
    v,scale
end
function prepare(A,tol)
    arr(A) && 1<=length(A)<=128 && arr(A[1]) && 1<=length(A[1])<=128 && all(r->arr(r)&&length(r)==length(A[1]),A) || throw(ArgumentError("bad matrix shape"))
    m,n=length(A),length(A[1]);v,scale=scale_array(Any[x for r in A for x in r]);rankTol=tol===nothing ? max(m,n)*EPS : tol
    rankTol isa Union{Integer,AbstractFloat} && !(rankTol isa Bool) && EPS<=rankTol<=0.5 || throw(ArgumentError("bad rank tolerance"))
    rankTol=Float64(rankTol);ns=normc(v);mat(m,n,(i,j)->v[(i-1)*n+j]),m,n,scale,rankTol,ns,prodc(rankTol,ns)
end
function rank_info(diag,threshold)
    rank=0;ambiguous=false;stopped=false
    for val in diag
        d=abs(val);threshold>0 && threshold/2<=d<=2*threshold && (ambiguous=true)
        if d>threshold
            if stopped;ambiguous=true;else;rank+=1;end
        else;stopped=true;end
    end
    rank,ambiguous
end
function factor_residual(S,L,U,perm,column)
    m,n=length(S),length(S[1]);den=normc(flat(S))
    r=mat(m,n,(i,j)->checked((column ? S[i][perm[j]] : S[perm[i]][j])-dotc(L[i],col(U,j))))
    den==0 ? 0. : divc(normc(flat(r)),den)
end
function pivoted_lu(A,tol=nothing)
    S,m,n,scale,rankTol,normScaled,threshold=prepare(A,tol);m==n||throw(ArgumentError("LU requires square matrix"))
    U=deepcopy(S);L=mat(n,n,(i,j)->i==j ? 1. : 0.);permutation=collect(1:n);pivots=Int[];parity=1;maxInitial=maximum(abs,flat(S));maxGrowth=maxInitial
    for k in 1:n
        p=k;for i in k+1:n;if abs(U[i][k])>abs(U[p][k]);p=i;end;end
        push!(pivots,p-1)
        if p!=k
            U[p],U[k]=U[k],U[p];permutation[p],permutation[k]=permutation[k],permutation[p];parity=-parity
            for j in 1:k-1;L[p][j],L[k][j]=L[k][j],L[p][j];end
        end
        U[k][k]==0&&continue
        for i in k+1:n
            f=divc(U[i][k],U[k][k]);L[i][k]=f;U[i][k]=0.
            for j in k+1:n;U[i][j]=checked(U[i][j]-prodc(f,U[k][j]));maxGrowth=max(maxGrowth,abs(U[i][j]));end
        end
    end
    diagonal=[U[i][i] for i in 1:n];_,ambiguous=rank_info(diagonal,threshold);fullRank=all(d->abs(d)>threshold,diagonal)&&!ambiguous
    (;L,U,permutation=permutation.-1,pivots,parity,scale,rankTol,normScaled,threshold,diagonal,ambiguous,fullRank,growthFactor=maxInitial==0 ? 0. : divc(maxGrowth,maxInitial),solveBackwardTolerance=64*n*EPS,factorResidual=factor_residual(S,L,U,permutation,false))
end
function pivoted_qr(A,tol=nothing)
    S,m,n,scale,rankTol,normScaled,threshold=prepare(A,tol);kmax=min(m,n);W=deepcopy(S);permutation=collect(1:n);pivots=Int[];reflectors=Vector{Float64}[]
    for k in 1:kmax
        p=k;best=normc(col(W,k,k))
        for j in k+1:n;v=normc(col(W,j,k));if v>best;best,p=v,j;end;end
        push!(pivots,p-1)
        if p!=k;for row in W;row[p],row[k]=row[k],row[p];end;permutation[p],permutation[k]=permutation[k],permutation[p];end
        if best==0;push!(reflectors,Float64[]);continue;end
        x=col(W,k,k);sg=x[1]>=0 ? 1. : -1.;v=[divc(z,best) for z in x];v[1]=checked(v[1]+sg);vn=normc(v);u=[divc(z,vn) for z in v];push!(reflectors,u)
        for j in k+1:n
            t=prodc(2.,dotc(u,col(W,j,k)))
            for i in k:m;W[i][j]=checked(W[i][j]-prodc(t,u[i-k+1]));end
        end
        W[k][k]=checked(-sg*best);for i in k+1:m;W[i][k]=0.;end
    end
    Q=mat(m,kmax,(i,j)->i==j ? 1. : 0.)
    for k in kmax:-1:1
        u=reflectors[k];isempty(u)&&continue
        for j in 1:kmax
            t=prodc(2.,dotc(u,col(Q,j,k)));for i in k:m;Q[i][j]=checked(Q[i][j]-prodc(t,u[i-k+1]));end
        end
    end
    R=W[1:kmax];diagonal=[R[i][i] for i in 1:kmax];rank,ambiguous=rank_info(diagonal,threshold)
    gram=mat(kmax,kmax,(i,j)->checked(dotc(col(Q,i),col(Q,j))-(i==j ? 1. : 0.)))
    (;Q,R,permutation=permutation.-1,pivots,reflectors,scale,rankTol,normScaled,threshold,diagonal,rank,ambiguous,factorResidual=factor_residual(S,Q,R,permutation,true),orthogonalityResidual=normc(flat(gram)))
end
function rhs(b,m)
    arr(b)&&length(b)==m||throw(ArgumentError("bad right-hand side"));scale_array(b)
end
function back(U,b,n)
    x=zeros(n);risk=false
    for i in n:-1:1;row=U[i][i+1:n];tail=x[i+1:n];v=checked(b[i]-dotc(row,tail));risk=risk||nearcancel(v,checked(abs(b[i])+dotmass(row,tail)),n);x[i]=divc(v,U[i][i]);end
    x,risk
end
function diagnostics(A,bs,bscale,ascale,normScaled,xs,Q,cancellationRisk)
    ratio=divc(bscale,ascale);coefficients=[prodc(z,ratio) for z in xs];actual=[divc(z,ratio) for z in coefficients];S=[[divc(Float64(v),ascale) for v in r] for r in A]
    pred=[dotc(r,actual) for r in S];r=[checked(v-p) for (v,p) in zip(bs,pred)];rn=normc(r);bn=normc(bs);xn=normc(actual);den=checked(prodc(normScaled,xn)+bn)
    normalizedResidual=den==0 ? (rn==0 ? 0. : nothing) : divc(rn,den)
    (;coefficients,cancellationRisk,projection=[prodc(v,bscale) for v in pred],residual=[prodc(v,bscale) for v in r],residualNormScaled=rn,relativeResidual=bn==0 ? (rn==0 ? 0. : nothing) : divc(rn,bn),normalizedResidual,backwardError=Q===nothing ? normalizedResidual : nothing,orthogonalityResidual=Q===nothing ? nothing : (bn==0 ? 0. : divc(normc([dotc(col(Q,i),r) for i in 1:length(Q[1])]),bn)))
end
function solve_pivoted_lu(A,b,tol=nothing)
    f=pivoted_lu(A,tol);f.fullRank||throw(ArgumentError("LU rank unresolved"));bs,scale=rhs(b,length(A));v=zeros(length(A));risk=false
    for i in 1:length(v);row=f.L[i][1:i-1];head=v[1:i-1];b0=bs[f.permutation[i]+1];v[i]=checked(b0-dotc(row,head));risk=risk||nearcancel(v[i],checked(abs(b0)+dotmass(row,head)),length(v));end
    x,br=back(f.U,v,length(v));d=diagnostics(A,bs,scale,f.scale,f.normScaled,x,nothing,risk||br)
    (d.backwardError===nothing||d.backwardError>f.solveBackwardTolerance)&&throw(ArgumentError("LU solve unresolved backward error"))
    (;d...,factor=f)
end
function least_squares_qr(A,b,tol=nothing)
    f=pivoted_qr(A,tol);m,n=length(A),length(A[1]);m>=n&&f.rank==n&&!f.ambiguous||throw(ArgumentError("QR requires unambiguous full column rank; use SVD for minimum norm"))
    bs,scale=rhs(b,m);y=[dotc(col(f.Q,j),bs) for j in 1:n];mass=[dotmass(col(f.Q,j),bs) for j in 1:n];risk=any(nearcancel(v,w,m) for (v,w) in zip(y,mass));risk&&normc(y)<=8*m*EPS*normc(bs)&&throw(ArgumentError("unresolved projected RHS cancellation"))
    v,br=back(f.R,y,n);x=zeros(n);for j in 1:n;x[f.permutation[j]+1]=v[j];end
    (;diagnostics(A,bs,scale,f.scale,f.normScaled,x,f.Q,risk||br)...,factor=f)
end
basis_projection(A,b,tol=nothing)=least_squares_qr(A,b,tol)
end
