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
exprel(z)=abs(z)<1e-4 ? 1+z/2+z*z/6+z^3/24+z^4/120 : expm1(z)/z
function damped_oscillator_reference(x,v,omega,gamma,t)
    x,v=bounded(x,-1e50,1e50),bounded(v,-1e50,1e50)
    omega,gamma,t=bounded(omega,2.0^-20,16),bounded(gamma,0,16),bounded(t,0,32)
    t==0&&return [x,v]
    q=sqrt(abs(omega-gamma)*(omega+gamma))
    z0=q*t
    if z0<1e-4
        z2=z0*z0;sgn=omega>=gamma ? -1 : 1
        cd=sgn*z2/2+z2*z2/24;sd=sgn*z2/6+z2*z2/120
        e=exp(-gamma*t);S=e*t*(1+sd);D=e*((1-gamma*t)+cd-gamma*t*sd)
        return [x*(e*(1+cd)+gamma*S)+v*S,v*D-omega*omega*x*S]
    end
    if omega>=gamma
        z=q*t;e=exp(-gamma*t);C=e*cos(z);S=e*t*sinc0(z)
    else
        slow=-omega*omega/(gamma+q);fast=-gamma-q;e=exp(slow*t);z=-2*q*t
        if q*t>=.05
            A,B=(v-fast*x)/(2*q),(slow*x-v)/(2*q)
            u,w=A*e,B*exp(fast*t)
            return [u+w,slow*u+fast*w]
        end
        C=.5*e*(1+exp(z));S=e*t*exprel(z)
    end
    [x*(C+gamma*S)+v*S,v*(C-gamma*S)-omega*omega*x*S]
end
function upwind_transport(values,c)
    p=state(values);n=length(p);dim(n,3,4096);c=bounded(c,-1,1);a=abs(c)
    map(eachindex(p)) do i
        u=p[i];d=p[mod1(i+(c>=0 ? -1 : 1),n)]
        u==d||a==0 ? u : a==1 ? d : scaledterms((1-a,a),(u,d))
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
    p=wave_state(values,boundary);n=length(p);v=wave_state(vdt,boundary,n);s,m=weight(c)
    [boundary=="fixed"&&(i==1||i==n) ? 0. : scaledterms((m,1,.5*s,.5*s),(p[i],v[i],p[mod1(i-1,n)],p[mod1(i+1,n)])) for i in 1:n]
end
function wave_step(previous,current,c,boundary="fixed")
    p=wave_state(current,boundary);n=length(p);old=wave_state(previous,boundary,n);s,m=weight(c)
    [boundary=="fixed"&&(i==1||i==n) ? 0. : scaledterms((2*m,-1,s,s),(p[i],old[i],p[mod1(i-1,n)],p[mod1(i+1,n)])) for i in 1:n]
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
