"""Bounded one-sided Jacobi SVD, PCA and least squares reference."""
module SmallSVD
export small_svd,truncated_svd,principal_components,least_squares_fit,least_squares_step,economy_svd,truncated_economy_svd,economy_pca
const LIMIT=1e100
const MIN_SCALE=1e-100
const ORTH=1e-14
const MAX_SWEEPS=64
function finite(x)
    isfinite(x)||throw(ArgumentError("Non-finite numerical arithmetic"))
    x
end
function value(x)
    x isa Real&&!(x isa Bool)&&-LIMIT<=x<=LIMIT&&isfinite(Float64(x))||throw(ArgumentError("Expected finite bounded numbers"))
    Float64(x)
end
function vector(x,n)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("Expected matching vector"))
    value.(x)
end
function array(a)
    a isa AbstractMatrix||throw(ArgumentError("Expected matrix"))
    m,n=size(a);1<=m<=128&&1<=n<=8&&n<=m||throw(ArgumentError("Expected bounded tall/square matrix"))
    value.(a)
end
function tolerance(t)
    t=value(t);1e-12<=t<=1e-2||throw(ArgumentError("Rank tolerance in [1e-12,1e-2]"));t
end
function count(k,n)
    k isa Integer&&!(k isa Bool)&&0<=k<=n||throw(ArgumentError("Invalid component count"))
end
function ksum(values)
    s=0.;c=0.
    for v in values
        t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t
    end
    finite(s+c)
end
dotc(a,b)=ksum(finite(u*v) for (u,v) in zip(a,b))
function grow(e,q)
    out=Float64[]
    for v in e
        t=finite(q+v);b=t-q;low=(q-(t-b))+(v-b);low!=0&&push!(out,low);q=t
    end
    q!=0&&push!(out,q);out
end
function expansion(values)
    e=Float64[];for v in values;e=grow(e,v);end;e
end
function add_product(e,a,b)
    (a==0||b==0)&&return e
    p=finite(a*b);abs(p)>=2.0^-968||throw(ArgumentError("Under-resolved cancellation-sensitive product"))
    grow(grow(e,finite(fma(a,b,-p))),p)
end
function precise_dot(a,b)
    e=Float64[];for (u,v) in zip(a,b);e=add_product(e,u,v);end;e
end
function expanded_dot(a,b)
    e=Float64[];for (u,v) in zip(a,b),q in v;e=add_product(e,u,q);end;ksum(e)
end
function covariance_entry(u,v,su,sv,m)
    e=Float64[];for q in precise_dot(u,v);e=add_product(e,Float64(m),q);end
    for a in su,b in sv;e=add_product(e,-a,b);end
    ksum(e)/(m*(m-1))
end
function anchor(col)
    lo,hi=extrema(col)
    (lo>0&&lo>=hi/2)||(hi<0&&-hi>=-lo/2) ? col[1] : 0.
end

normc(a)=foldl(hypot,a;init=0.)
columns(a)=[a[:,j] for j in axes(a,2)]
maxabs(a)=maximum(abs,a)
function rotate!(a,b,c,s)
    for i in eachindex(a)
        u,v=a[i],b[i];a[i]=c*u-s*v;b[i]=s*u+c*v
    end
end
function orth(cols)
    e=0.
    for i in eachindex(cols),j in 1:i
        e=max(e,abs(dotc(cols[i],cols[j])-(i==j ? 1. : 0.)))
    end
    e
end
function decompose(a,rt)
    m,n=size(a);scale=maxabs(a)
    0<scale<MIN_SCALE&&throw(ArgumentError("Nonzero matrix scale below 1e-100"))
    b=columns(scale==0 ? zeros(m,n) : a./scale)
    v=[[i==j ? 1. : 0. for j in 1:n] for i in 1:n]
    frob=normc(Iterators.flatten(b));tiny=ORTH*frob
    sweeps=-1
    for sweep in 0:MAX_SWEEPS-1
        changed=false
        for i in 1:n,j in i+1:n
            alpha=dotc(b[i],b[i]);beta=dotc(b[j],b[j]);gamma=dotc(b[i],b[j])
            (sqrt(alpha)<=tiny||sqrt(beta)<=tiny||abs(gamma)<=ORTH*sqrt(alpha)*sqrt(beta))&&continue
            tau=(beta-alpha)/(2*gamma);t=(tau<0 ? -1. : 1.)/(abs(tau)+hypot(1,tau));c=1/hypot(1,t);s=c*t
            rotate!(b[i],b[j],c,s);rotate!(v[i],v[j],c,s);changed=true
        end
        if !changed;sweeps=sweep;break;end
    end
    sweeps>=0||throw(ArgumentError("Jacobi SVD sweep limit exceeded"))
    ordered=sort([(i,normc(col)) for (i,col) in enumerate(b)];by=q->(-q[2],q[1]))
    singular=[finite(s*scale) for (_,s) in ordered];rank=sum(s>rt*ordered[1][2] for (_,s) in ordered)
    left=Vector{Vector{Float64}}();right=Vector{Vector{Float64}}()
    for (i,s) in ordered
        k=argmax(abs.(v[i]));sign=v[i][k]<0 ? -1. : 1.
        push!(right,sign.*v[i])
        length(left)<rank&&push!(left,sign.*b[i]./s)
    end
    errors=[a[i,j]-ksum(u[i]*singular[k]*right[k][j] for (k,u) in enumerate(left)) for i in 1:m,j in 1:n]
    residual=normc(errors);full=normc(a)
    (singularValues=singular,rank=rank,rankThreshold=rt*singular[1],conditionEstimate=rank==0 ? nothing : singular[1]/singular[rank],left=[left[k][i] for i in 1:m,k in 1:rank],right=hcat(right...),sweeps=sweeps,
      residualNorm=finite(residual),relativeResidual=full==0 ? 0. : residual/full,
      orthogonalityError=max(orth(left),orth(right)))
end
small_svd(a,rank_tolerance=1e-12)=decompose(array(a),tolerance(rank_tolerance))
function reconstruct(s,m,n,k)
    [ksum(s.left[i,p]*s.singularValues[p]*s.right[j,p] for p in 1:k) for i in 1:m,j in 1:n]
end
function truncated_svd(a,k,rank_tolerance=1e-12)
    x=array(a);m,n=size(x);count(k,n);s=decompose(x,tolerance(rank_tolerance));used=min(k,s.rank)
    approx=reconstruct(s,m,n,used);residual=normc(x.-approx);full=normc(x)
    (matrix=approx,rank=s.rank,componentsUsed=used,singularValues=s.singularValues,
      residualNorm=residual,relativeResidual=full==0 ? 0. : residual/full,tailEnergy=ksum(v*v for v in s.singularValues[used+1:end]))
end
function principal_components(samples,k,rank_tolerance=1e-12)
    x=array(samples);m,n=size(x);count(k,n);m>=2||throw(ArgumentError("PCA requires at least two samples"))
    ref=anchor.(columns(x));offsets=[x[i,j]-ref[j] for i in 1:m,j in 1:n];oc=columns(offsets)
    totals=expansion.(oc);delta=[ksum(e)/m for e in totals];mean=[ksum((ref[j],delta[j])) for j in 1:n]
    centred=[offsets[i,j]-delta[j] for i in 1:m,j in 1:n]
    s=decompose(centred,tolerance(rank_tolerance));used=min(k,s.rank)
    covariance=[covariance_entry(oc[i],oc[j],totals[i],totals[j],m) for i in 1:n,j in 1:n]
    variance=[finite(v*v/(m-1)) for v in s.singularValues];total=ksum(variance)
    scores=[ksum(precise_dot(centred[i,:],s.right[:,p])) for i in 1:m,p in 1:used]
    projected=[ksum(precise_dot(scores[i,:],s.right[j,1:used])) for i in 1:m,j in 1:n]
    reconstructed=used==n ? copy(x) : [ksum(expansion((ref[j],delta[j],projected[i,j]))) for i in 1:m,j in 1:n]
    (mean=mean,covariance=covariance,explainedVariance=variance,explainedVarianceRatio=[total==0 ? 0. : v/total for v in variance],
     components=s.right,rank=s.rank,componentsUsed=used,scores=scores,reconstructed=reconstructed,
     residualNorm=normc(centred.-projected),zeroVariance=maxabs(centred)==0,orthogonalityError=s.orthogonalityError)
end
function least_squares_fit(a,b,rank_tolerance=1e-12)
    x=array(a);m,n=size(x);y=vector(b,m);s=decompose(x,tolerance(rank_tolerance))
    weights=[finite(ksum(precise_dot(s.left[:,k],y))/s.singularValues[k]) for k in 1:s.rank]
    coefficients=[ksum(precise_dot(weights,s.right[i,1:s.rank])) for i in 1:n]
    fits=[precise_dot(x[i,:],coefficients) for i in 1:m];fitted=ksum.(fits)
    residual_e=[grow(-fits[i],y[i]) for i in 1:m];residual=ksum.(residual_e)
    (coefficients=coefficients,fitted=fitted,residual=residual,residualNorm=normc(residual),
     normalResidual=[expanded_dot(c,residual_e) for c in columns(x)],rank=s.rank,singularValues=s.singularValues)
end
function least_squares_step(a,b,beta,learning_rate)
    x=array(a);m,n=size(x);y=vector(b,m);w=vector(beta,n);scale=maxabs(x)
    0<scale<MIN_SCALE&&throw(ArgumentError("Nonzero matrix scale below 1e-100"))
    learning_rate isa Real&&!(learning_rate isa Bool)&&isfinite(Float64(learning_rate))&&learning_rate>=0||throw(ArgumentError("Expected nonnegative finite learning rate"))
    eta=Float64(learning_rate)
    residual_e=[grow(precise_dot(x[i,:],w),-y[i]) for i in 1:m];residual=ksum.(residual_e)
    gradient=[expanded_dot(c,residual_e)/m for c in columns(x)]
    next=[ksum(add_product([v],-eta,g)) for (v,g) in zip(w,gradient)]
    next_r=[ksum(grow(precise_dot(x[i,:],next),-y[i])) for i in 1:m]
    curvature=ksum(v*v for v in x)/m;safe=curvature==0 ? nothing : finite(1/curvature)
    (gradient=gradient,next=next,loss=dotc(residual,residual)/(2*m),nextLoss=dotc(next_r,next_r)/(2*m),
     safeMaxRate=safe,safeStep=safe===nothing||eta<=safe)
end

# A3 depth: one shared Jacobi kernel.
function economy_array(a)
    a isa AbstractMatrix || throw(ArgumentError("Expected matrix"));m,n=size(a)
    1<=m<=128&&1<=n<=128&&min(m,n)<=16||throw(ArgumentError("Expected smaller dimension at most 16"))
    all(v->v isa Union{Integer,AbstractFloat} && !(v isa Bool) && (v==0 || abs(value(v))>=1e-200),a)||throw(ArgumentError("Under-resolved input scale"))
    x=value.(a);scale=maxabs(x);scale=scale==0 ? 1. : scale
    any(v->v!=0&&abs(v/scale)<1e-100,x)&&throw(ArgumentError("Under-resolved input scale"));x
end
function complete_columns(existing,dim,p)
    cs=copy(existing)
    while length(cs)<p
        best=Float64[];bn=-1.
        for i in 1:dim
            u=[Float64(i==j) for j in 1:dim]
            for pass in 1:2,c in cs
                d=dotc(u,c);u.-=d.*c
            end
            z=normc(u);if z>bn;bn=z;best=u;end
        end
        bn>=1e-8||throw(ArgumentError("Orthogonal completion unresolved"));push!(cs,best./bn)
    end
    cs
end
gap_ambiguous(v,k,m,n)=0<k<length(v)&&v[k]-v[k+1]<=64*max(m,n)*eps(Float64)*v[1]
function economy_core(x,rt)
    m,n=size(x);p=min(m,n);wide=m<n;s=decompose(wide ? permutedims(x) : x,rt)
    retained=[s.left[:,j] for j in 1:s.rank];other=hcat(complete_columns(retained,max(m,n),p)...)
    left,right=wide ? (s.right,other) : (other,s.right)
    err=max(orth(columns(left)),orth(columns(right)));isfinite(err)&&err<=1e-10||throw(ArgumentError("Economy orthogonality unresolved"))
    singular=s.singularValues;threshold=s.rankThreshold
    (left=left,right=right,singularValues=singular,effectiveSingularValues=[i<=s.rank ? v : 0. for (i,v) in enumerate(singular)],rank=s.rank,rankThreshold=threshold,rankAmbiguous=threshold!=0&&any(v->threshold/2<=v<=2*threshold,singular),basisAmbiguous=s.rank<p||any(k->gap_ambiguous(singular,k,m,n),1:p-1),sweeps=s.sweeps,residualNorm=s.residualNorm,relativeResidual=s.relativeResidual,orthogonalityError=err,transposed=wide)
end
economy_svd(a,rank_tolerance=1e-12)=economy_core(economy_array(a),tolerance(rank_tolerance))
function tail_diagnostics(x,approx,s,used)
    scale=maxabs(x);scale=scale==0 ? 1. : scale;residual=finite(normc(x.-approx))
    tail=ksum((v/scale)^2 for v in s.singularValues[used+1:end]);energy=(residual/scale)^2;total=normc(x./scale)^2
    discrepancy=total==0 ? 0. : abs(energy-tail)/total;isfinite(discrepancy)&&discrepancy<=1e-10||throw(ArgumentError("Rank-k residual inconsistent with singular tail"))
    (residualNorm=residual,relativeResidual=total==0 ? 0. : residual/scale/sqrt(total),tailEnergy=tail*scale*scale,tailEnergyScaled=tail,residualEnergyScaled=energy,energyDiscrepancy=discrepancy)
end
function truncated_economy_svd(a,k,rank_tolerance=1e-12)
    x=economy_array(a);m,n=size(x);count(k,min(m,n));k=Int(k);s=economy_core(x,tolerance(rank_tolerance));used=min(k,s.rank)
    approx=reconstruct(s,m,n,used)
    (;matrix=approx,rank=s.rank,rankAmbiguous=s.rankAmbiguous,selectionAmbiguous=gap_ambiguous(s.singularValues,used,m,n),componentsUsed=used,singularValues=s.singularValues,tail_diagnostics(x,approx,s,used)...)
end
function economy_pca(samples,k,standardize=false,rank_tolerance=1e-12)
    x=economy_array(samples);m,n=size(x);count(k,min(m,n));k=Int(k);m>=2&&standardize isa Bool||throw(ArgumentError("PCA requires two samples and a Boolean standardize flag"))
    ref=anchor.(columns(x));offsets=[x[i,j]-ref[j] for i in 1:m,j in 1:n];oc=columns(offsets);totals=expansion.(oc)
    delta=[ksum(e)/m for e in totals];mean=[ksum((ref[j],delta[j])) for j in 1:n]
    centred=[offsets[i,j]-delta[j] for i in 1:m,j in 1:n];cc=columns(centred);constant=[all(v->v==c[1],c) for c in oc]
    std=[constant[j] ? 0. : finite(normc(c)/sqrt(m-1)) for (j,c) in enumerate(cc)]
    any(j->!constant[j]&&std[j]==0,1:n)&&throw(ArgumentError("Unresolved standard deviation"))
    divisor=[standardize&&!constant[j] ? std[j] : 1. for j in 1:n]
    y=[constant[j] ? 0. : finite(centred[i,j]/divisor[j]) for i in 1:m,j in 1:n]
    s=economy_core(y,tolerance(rank_tolerance));used=min(k,s.rank)
    covcols=standardize ? columns(y) : oc;covtotals=standardize ? expansion.(covcols) : totals
    covariance=[constant[i]||constant[j] ? 0. : covariance_entry(covcols[i],covcols[j],covtotals[i],covtotals[j],m) for i in 1:n,j in 1:n]
    scale=maxabs(y);scale=scale==0 ? 1. : scale;variance_scaled=[(v/scale)^2/(m-1) for v in s.singularValues];total=ksum(variance_scaled)
    variance=[finite(v*scale*scale) for v in variance_scaled]
    scores=[ksum(precise_dot(y[i,:],s.right[:,p])) for i in 1:m,p in 1:used]
    projected=[ksum(precise_dot(scores[i,:],s.right[j,1:used])) for i in 1:m,j in 1:n]
    reconstructed=[finite(ksum(expansion((ref[j],delta[j],projected[i,j]*divisor[j])))) for i in 1:m,j in 1:n]
    (;standardize,mean,standardDeviation=std,constantColumns=constant,covariance,components=s.right,rank=s.rank,rankAmbiguous=s.rankAmbiguous,selectionAmbiguous=gap_ambiguous(s.singularValues,used,m,n),componentsUsed=used,explainedVariance=variance,explainedVarianceRatio=[total==0 ? 0. : v/total for v in variance_scaled],scores,reconstructed,originalResidualNorm=finite(normc(x.-reconstructed)),zeroVariance=total==0,orthogonalityError=s.orthogonalityError,tail_diagnostics(y,projected,s,used)...)
end
end
