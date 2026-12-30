module LaplaceResponse
export laplace_exponential_polynomial,laplace_oscillation,causal_green,exponential_convolution,
       first_order_response,volterra_exponential_response,volterra_exponential_grid,laplace_transform_info
function bounded(x,lo,hi)
    x isa Real&&!(x isa Bool)&&isfinite(x)&&lo<=x<=hi||throw(ArgumentError("outside numerical domain"))
    Float64(x)
end
rate(a)=bounded(a,-50,50)
vrate(a)=bounded(a,-20,20)
time(t)=bounded(t,-10,10)
ptime(t)=bounded(t,0,10)
mul(x,y)=(x[1]*y[1]-x[2]*y[2],x[1]*y[2]+x[2]*y[1])
scalar(x,k)=(x[1]*k,x[2]*k)
const SCALE=2.0^100
const SCALE2=SCALE*SCALE
function grow(e,q)
    out=Float64[]
    for v in e
        s=q+v;b=s-q;lo=(q-(s-b))+(v-b);lo!=0&&push!(out,lo);q=s
    end
    q!=0&&push!(out,q);out
end
function expansion(xs)
    e=Float64[];for x in xs;e=grow(e,x);end;e
end
total(e)=foldl(+,e;init=0.)
function add_product(e,a,b)
    p=a*b;grow(grow(e,fma(a,b,-p)),p)
end
scaled_product_add(c,a,b)=total(add_product([c*SCALE],a*SCALE,b))
scaled_difference_product(a,b,y)=total(add_product(add_product([SCALE],a*SCALE,y),-b*SCALE,y))
exact_sum(xs)=total(expansion(xs))
function squared_components(parts,w,v)
    d2=Float64[];for x in parts,y in parts;d2=add_product(d2,x*SCALE,y*SCALE);end
    ws=w*SCALE;vs=v*SCALE
    plus=total(add_product(add_product(d2,ws,ws),vs,vs))
    sinreal=total(add_product(add_product(d2,vs,vs),-ws,ws))
    cosimag=total(add_product(add_product(-d2,vs,vs),-ws,ws))
    cross=Float64[];for x in parts;cross=add_product(cross,2*x*SCALE,ws);end
    (plus,sinreal,cosimag,total(cross))
end
unscale_product(term,factor,den)=abs(term)<1e-200 ? (term*(factor/den))/SCALE2 : (term/SCALE2/den)*factor

function reciprocal(x,y)
    r=hypot(x,y);r>=1e-12||throw(ArgumentError("pole separation below 1e-12"))
    d=r*r;(x/d,-y/d)
end
function shift(a,sigma,omega)
    a=rate(a);sigma=bounded(sigma,-1000,1000);omega=bounded(omega,-1000,1000)
    sigma>a||throw(ArgumentError("outside unilateral ROC"))
    sigma-a,omega
end
function laplace_exponential_polynomial(a,k,sigma,omega)
    d,omega=shift(a,sigma,omega)
    k isa Integer&&!(k isa Bool)&&0<=k<=8||throw(ArgumentError("degree bound"))
    z=reciprocal(d,omega);w=z
    for j in 1:k;w=scalar(mul(w,z),j);end;w
end
function laplace_oscillation(kind,a,freq,sigma,omega)
    d,omega=shift(a,sigma,omega);freq=rate(freq)
    kind in ("cos","sin")||throw(ArgumentError("unknown oscillator"))
    freq==0&&return kind=="sin" ? (0.,0.) : reciprocal(d,omega)
    l,r=hypot(d,omega-freq),hypot(d,omega+freq)
    min(l,r)>=1e-12||throw(ArgumentError("pole separation below 1e-12"))
    den=(l*l)*(r*r);plus,sinreal,cosimag,cross=squared_components(expansion((Float64(sigma),-Float64(a))),omega,freq)
    kind=="cos" ? (unscale_product(plus,d,den),unscale_product(cosimag,omega,den)) :
        (unscale_product(sinreal,freq,den),unscale_product(cross,-freq,den))
end
function causal_green(a,t,tau=0)
    a=rate(a);t=time(t);tau=time(tau);dt=t-tau
    exact_sum((t,-tau,-10.))<=0||throw(ArgumentError("causal lag exceeds 10"))
    dt<0 ? 0. : exp(a*dt)
end
function exprel_minus_one(z)
    if abs(z)<=.5
        term=z/2;s=term
        for j in 2:16;term*=z/(j+1);s+=term;end
        return s
    end
    expm1(z)/z-1
end
exprel_negative(z)=abs(z)<=1e-4 ? 1+z*(1/2+z*(1/6+z*(1/24+z/120))) : expm1(z)/z
function exponential_convolution(a,b,t)
    a=rate(a);b=rate(b);t=time(t)
    t<=0 ? 0. : (t*exprel_negative(-abs(a-b)*t))*exp(max(a,b)*t)
end
function first_order_response(a,b,y0,t)
    a=rate(a);b=rate(b);y0=bounded(y0,-1e6,1e6);t=ptime(t)
    d=exact_sum((a,-b));z=-d*t;ea=exp(a*t)
    abs(z)<=.5&&return exact_sum(((y0+t)*SCALE,(t*SCALE)*exprel_minus_one(z)))*(ea/SCALE)
    d>0&&return (scaled_difference_product(a,b,y0)*(ea/SCALE)-exp(b*t))/d
    y0*ea+exponential_convolution(a,b,t)
end
function volterra_exponential_response(a,b,lam,t)
    a=vrate(a);b=vrate(b);lam=vrate(lam);t=ptime(t)
    c=a+lam;z=exact_sum((a,lam,-b))*t
    abs(z)<=.5&&return exact_sum((scaled_product_add(1.,lam,t),(lam*SCALE)*t*exprel_minus_one(z)))*(exp(b*t)/SCALE)
    C=exponential_convolution(c,b,t)
    b>c ? exp(c*t)+(b-a)*C : exp(b*t)+lam*C
end
function volterra_exponential_grid(a,b,lam,T,steps)
    a=vrate(a);b=vrate(b);lam=vrate(lam);T=bounded(T,1e-10,10)
    steps isa Integer&&!(steps isa Bool)&&1<=steps<=4096||throw(ArgumentError("grid step bound"))
    h=T/steps;r=exp(a*h);q=r*(scaled_product_add(Float64(steps),lam,T)/SCALE/steps)
    force=expm1(exact_sum((b,-a))*h)
    ts=Float64[];ys=Float64[];zs=Float64[];z=0.;y=1.
    for i in 0:steps
        t=i*h;f=exp(b*t);direct=f+lam*z
        if lam==0;y=f
        elseif a!=b&&abs(direct)>=.25*(abs(f)+abs(lam*z));y=direct;end
        push!(ts,t);push!(ys,y);push!(zs,z)
        if i<steps;y=q*y+(r*f)*force;z=q*z+(r*h)*f;end
    end
    (times=ts,values=ys,auxiliary=zs,step=h,homogeneousMultiplier=q,contractive=abs(q)<1)
end
function laplace_transform_info(kind,a,parameter)
    a=rate(a)
    if kind=="poly"
        parameter isa Integer&&!(parameter isa Bool)&&0<=parameter<=8||throw(ArgumentError("degree bound"))
        poles=[(point=(a,0.),order=Int(parameter)+1)]
    elseif kind in ("cos","sin")
        par=rate(parameter)
        if par==0&&kind=="sin"
            return (roc="all-complex",boundary=nothing,poles=NamedTuple[],evaluatorRequiresRealGreaterThan=a)
        end
        v=abs(par)
        poles=v==0 ? [(point=(a,0.),order=1)] : [(point=(a,-v),order=1),(point=(a,v),order=1)]
    else
        throw(ArgumentError("unknown transform family"))
    end
    (roc="strict-right",boundary=a,poles=poles,evaluatorRequiresRealGreaterThan=a)
end

end
