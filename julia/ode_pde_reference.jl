module OdePdeReference
export logistic_reference,damped_oscillator_reference,upwind_transport,wave_start,wave_step,laplace_jacobi
function bounded(x,lo,hi)
    x isa Real && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("Value outside reference domain"))
    Float64(x)
end
function sumterms(a)
    total=correction=0.
    for x in a
        nxt=total+x
        correction+=abs(total)>=abs(x) ? (total-nxt)+x : (x-nxt)+total
        total=nxt
    end
    total+correction
end
function scaledterms(weights,values)
    m=maximum(abs,values);k=0<m<2.0^-970 ? 2.0^52 : 1.
    sumterms((v*k*w for (w,v) in zip(weights,values)))/k
end
# Bounded six-factor expansions, common scale 2^192.
function grow(e,x)
    q=x;out=Float64[]
    for v in e
        t=q+v;b=t-q;lo=(q-(t-b))+(v-b)
        lo!=0&&push!(out,lo);q=t
    end
    q!=0&&push!(out,q);out
end
function expanded(terms)
    e=Float64[]
    for factors in terms
        any(iszero,factors)&&continue
        a=sort!([x*2.0^32 for x in factors];by=abs,rev=true);part=[a[1]]
        for b in a[2:end]
            nxt=Float64[]
            for x in part;p=x*b;nxt=grow(grow(nxt,fma(x,b,-p)),p);end
            part=nxt
        end
        pad=2.0^(32*(6-length(a)))
        for x in part;e=grow(e,x*pad);end
    end
    sum(e;init=0.)*2.0^-192
end
function preciseweighted(weights,values,terms)
    r=scaledterms(weights,values);m=maximum(abs,values)
    m>=2.0^-970&&abs(r)>=.125*m ? r : expanded(terms)
end
function neardamping(x,v,o,g,t,q)
    z2=(q*t)^2*(o>=g ? -1 : 1);cd=sd=0.;a=b=1.
    for k in 1:8
        a*=z2/((2*k-1)*(2*k));b*=z2/((2*k)*(2*k+1));cd+=a;sd+=b
    end
    pos=expanded(((x,),(v,t),(g,x,t),(cd,x),(sd,v,t),(sd,g,x,t)))
    vel=expanded(((v,),(-1,g,v,t),(-1,o,o,x,t),(cd,v),(-1,sd,g,v,t),(-1,sd,o,o,x,t)))
    e=exp(-g*t);[e*pos,e*vel]
end
function overdamped(x,v,o,g,t,q)
    x==0&&v==0&&return [0.,0.]
    slow=-o*o/(g+q);fast=-g-q
    scale=2.0^(-max(-1022,floor(Int,log2(max(abs(x),abs(v))))));X=x*scale;V=v*scale
    a=expanded(((V,),(-1,fast,X)));b=expanded(((V,),(-1,slow,X)))
    residual=expanded(((V,V),(2,g,X,V),(o,o,X,X)))
    if abs(a)<abs(b)&&b!=0;a=residual/b;elseif a!=0;b=residual/a;end
    decay(amplitude,z)=(e=exp(z/2);(amplitude*e)*e)
    A=(a/(2*q))/scale;B=(-b/(2*q))/scale
    [expanded(((decay(A,slow*t),),(decay(B,fast*t),))),expanded(((decay(slow*A,slow*t),),(decay(fast*B,fast*t),)))]
end
function dim(n,lo,hi)
    n isa Integer && !(n isa Bool) && lo<=n<=hi || throw(ArgumentError("Invalid grid dimension"))
end
function state(a,n=length(a))
    a isa AbstractVector && length(a)==n && 3<=n<=16384 || throw(ArgumentError("Invalid grid"))
    [bounded(v,-1e100,1e100) for v in a]
end
function logistic_reference(x,r,t)
    x,r,t=bounded(x,0,1),bounded(r,-16,16),bounded(t,0,32)
    (x==0||x==1||r==0||t==0)&&return x
    z=log(x)-log1p(-x)+r*t
    z>=0&&return 1/(1+exp(-z))
    e=exp(z);e/(1+e)
end
sinc0(z)=abs(z)<1e-4 ? 1-z*z/6+z^4/120 : sin(z)/z
function damped_oscillator_reference(x,v,omega,gamma,t)
    x,v=bounded(x,-1e50,1e50),bounded(v,-1e50,1e50)
    omega,gamma,t=bounded(omega,2.0^-20,16),bounded(gamma,0,16),bounded(t,0,32)
    t==0&&return [x,v]
    q=sqrt(abs(omega-gamma)*(omega+gamma))
    z0=q*t
    z0<.05&&return neardamping(x,v,omega,gamma,t,q)
    omega<gamma&&return overdamped(x,v,omega,gamma,t,q)
    z=q*t;e=exp(-gamma*t);C=e*cos(z);S=e*t*sinc0(z)
    [expanded(((x,C),(x,gamma,S),(v,S))),expanded(((v,C),(-1,v,gamma,S),(-1,omega,omega,x,S)))]
end
function upwind_transport(values,c)
    p=state(values);n=length(p);dim(n,3,4096);c=bounded(c,-1,1);a=abs(c)
    map(eachindex(p)) do i
        u=p[i];d=p[mod1(i+(c>=0 ? -1 : 1),n)]
        u==d||a==0 ? u : a==1 ? d : preciseweighted((1-a,a),(u,d),((u,),(-1,a,u),(a,d)))
    end
end
function wave_state(values,boundary,n=length(values))
    p=state(values,n);dim(n,3,4096)
    boundary in ("fixed","periodic") && !(boundary=="fixed"&&(p[1]!=0||p[end]!=0)) || throw(ArgumentError("Invalid wave boundary"))
    p
end
function weight(c)
    c=bounded(c,0,1);s=c*c
    c>0&&s<2.0^-1021&&throw(ArgumentError("Under-resolved squared Courant number"))
    s,(1-c)*(1+c)
end
function wave_start(values,vdt,c,boundary="fixed")
    p=wave_state(values,boundary);n=length(p);v=wave_state(vdt,boundary,n);c=bounded(c,0,1);s,m=weight(c)
    [boundary=="fixed"&&(i==1||i==n) ? 0. : preciseweighted((m,1,.5*s,.5*s),(p[i],v[i],p[mod1(i-1,n)],p[mod1(i+1,n)]),((p[i],),(v[i],),(-1,c,c,p[i]),(.5,c,c,p[mod1(i-1,n)]),(.5,c,c,p[mod1(i+1,n)]))) for i in 1:n]
end
function wave_step(previous,current,c,boundary="fixed")
    p=wave_state(current,boundary);n=length(p);old=wave_state(previous,boundary,n);c=bounded(c,0,1);s,m=weight(c)
    [boundary=="fixed"&&(i==1||i==n) ? 0. : preciseweighted((2*m,-1,s,s),(p[i],old[i],p[mod1(i-1,n)],p[mod1(i+1,n)]),((2,p[i]),(-1,old[i]),(-2,c,c,p[i]),(c,c,p[mod1(i-1,n)]),(c,c,p[mod1(i+1,n)]))) for i in 1:n]
end
function laplace_jacobi(values,rows,cols)
    dim(rows,3,128);dim(cols,3,128);p=state(values,rows*cols);out=copy(p);residual=0.
    for i in 2:rows-1,j in 2:cols-1
        k=(i-1)*cols+j;v=sumterms((p[k-1],p[k+1],p[k-cols],p[k+cols]))/4
        out[k]=v;residual=max(residual,abs(v-p[k]))
    end
    out,residual
end
end
