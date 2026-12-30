module ConservativeSpectral
export burgers_rusanov_step,spectral_product_alias,boundary_layer_profile
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int128(x)
end
function arr(a,lo,hi)
    a isa AbstractVector && lo<=length(a)<=hi || throw(ArgumentError("shape"))
    collect(a)
end
function rat(a,b=Int128(1))
    g=gcd(a,b);a=div(a,g);b=div(b,g)
    b==1 ? string(a) : string(a,"/",b)
end
tv(a)=sum(abs(a[i]-a[mod1(i+1,length(a))]) for i in eachindex(a))
function burgers_rusanov_step(numerators,scale,p,q)
    s=integer(scale,1,64);p=integer(p,0,64);q=integer(q,1,64)
    a=Int128[integer(x,-8*s,8*s) for x in arr(numerators,2,128)];M=maximum(abs.(a));n=length(a)
    p*M<=q*s||throw(ArgumentError("CFL lambda M exceeds one"))
    Q=Int128[a[i]^2+a[mod1(i+1,n)]^2-2*M*(a[mod1(i+1,n)]-a[i]) for i in eachindex(a)]
    D=4*q*s*s;U=Int128[4*q*s*a[i]-p*(Q[i]-Q[mod1(i-1,n)]) for i in eachindex(a)]
    sum(U)*s==sum(a)*D&&all(x->abs(x)*s<=M*D,U)||error("exact conservation/range certificate")
    (maxSpeed=rat(M,s),courant=rat(p*M,q*s),fluxes=rat.(Q,4*s*s),next=rat.(U,D),
     massBefore=rat(sum(a),s),massAfter=rat(sum(U),D),entropyBefore=rat(sum(a.^2),2*s*s),entropyAfter=rat(sum(U.^2),2*D*D),
     totalVariationBefore=rat(tv(a),s),totalVariationAfter=rat(tv(U),D))
end
function spectral_product_alias(a,b,grid)
    a=arr(a,1,17);b=arr(b,length(a),length(a));isodd(length(a))||throw(ArgumentError("odd modal length"))
    K=div(length(a)-1,2);N=Int(integer(grid,2*K+1,64))
    clean(z)=Int[integer(x,-16,16) for x in arr(z,2,2)]
    A=clean.(a);B=clean.(b);full=[zeros(Int,2) for _ in 1:4*K+1]
    for (i,(x,y)) in enumerate(A),(j,(u,v)) in enumerate(B)
        full[i+j-1][1]+=x*u-y*v;full[i+j-1][2]+=x*v+y*u
    end
    retained=deepcopy(full[K+1:3*K+1]);aliased=deepcopy(retained);collisions=0
    for k in -K:K,m in -2*K:2*K
        if m!=k&&rem(m-k,N)==0
            aliased[k+K+1].+=full[m+2*K+1];collisions+=1
        end
    end
    difference=[z-r for (z,r) in zip(aliased,retained)]
    (band=K,grid=N,full=full,retained=retained,aliased=aliased,difference=difference,collisionCount=collisions,safePadding=N>3*K,aliasFree=all(z->all(==(0),z),difference))
end
function boundary_layer_profile(p,q,n)
    q=Int(integer(q,1,1024));p=Int(integer(p,1,q));n=Int(integer(n,2,4096))
    den=-expm1(-q/p)
    samples=[i==0 ? 0. : i==n ? 1. : exp(-((n-i)*q)/(n*p))*(-expm1(-(i*q)/(n*p)))/den for i in 0:n]
    (epsilon=rat(p,q),layerStart=rat(q-p,q),cellsPerLayer=rat(n*p,q),fullCells=div(n*p,q),samples=samples)
end
end
