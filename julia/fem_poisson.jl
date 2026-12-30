module FemPoisson
export poisson_fem_1d
function integer(x,limit)
    x isa Integer && !(x isa Bool) && -limit<=x<=limit || throw(ArgumentError("bounded integer"))
    Int128(x)
end
function checkedvec(a,lo,hi,limit)
    a isa AbstractVector && lo<=length(a)<=hi || throw(ArgumentError("shape"))
    Int128[integer(x,limit) for x in a]
end
function rat(a,b=Int128(1))
    g=gcd(a,b);a=div(a,g);b=div(b,g)
    b==1 ? string(a) : string(a,"/",b)
end
function residual(h,F,S,D,q)
    n=length(h)
    [(i==1 ? -S[1] : i==n+1 ? S[n]-D*q : S[i-1]-S[i])-div(D,12)*F[i] for i in 1:n+1]
end
energy(h,F,S,U,D,q)=sum(h .* S .* S)-div(D,6)*sum(F .* U)-2*D*q*U[end]
function poisson_fem_1d(mesh,force,left,right,kind="dirichlet",trial=nothing)
    x=checkedvec(mesh,2,17,8);f=checkedvec(force,3,3,8);l=integer(left,16);r=integer(right,16)
    kind in ("dirichlet","flux")||throw(ArgumentError("right boundary kind"))
    h=diff(x);all(>(0),h)||throw(ArgumentError("strictly increasing mesh"))
    n=length(h);L=sum(h);F=zeros(Int128,n+1);elementLoads=Vector{String}[]
    for i in 1:n
        v=h[i];a=f[1]+f[2]*x[i]+f[3]*x[i]^2;b=v*(f[2]+2*f[3]*x[i]);c=f[3]*v*v
        A=v*(6*a+2*b+c);B=v*(6*a+4*b+3*c)
        F[i]+=A;F[i+1]+=B;push!(elementLoads,[rat(A,12),rat(B,12)])
    end
    P=Int128[0]
    for i in 2:n;push!(P,P[end]+F[i]);end
    dir=kind=="dirichlet";D=dir ? 12*L : Int128(12);q=dir ? Int128(0) : r
    S0=dir ? 12*(r-l)+sum(h.*P) : F[n+1]+12*r+P[end]
    S=S0 .- (dir ? L : Int128(1)).*P;U=Int128[D*l]
    for i in 1:n;push!(U,U[end]+h[i]*S[i]);end
    E=energy(h,F,S,U,D,q);R=residual(h,F,S,D,q);T=nothing
    if trial!==nothing
        t=checkedvec(trial,n+1,n+1,16)
        t[1]==l&&(!dir||t[end]==r)||throw(ArgumentError("trial violates fixed boundary"))
        H=prod(h);DT=D*H;UT=t.*DT;ST=div.(diff(UT),h)
        ET=energy(h,F,ST,UT,DT,q);gap=ET-E*H*H;var=sum(h.*(ST .- S.*H).^2)
        gap==var||error("energy certificate mismatch")
        T=(energy=rat(ET,2*DT*DT),gap=rat(gap,2*DT*DT),variationEnergy=rat(var,2*DT*DT),weakResidual=rat.(residual(h,F,ST,DT,q),DT))
    end
    (elementStiffness=[rat(1,v) for v in h],elementLoads=elementLoads,
     stiffnessDiagonal=vcat([rat(1,h[1])],[rat(h[i-1]+h[i],h[i-1]*h[i]) for i in 2:n],[rat(1,h[end])]),
     stiffnessOffDiagonal=[rat(-1,v) for v in h],loads=rat.(F,12),values=rat.(U,D),slopes=rat.(S,D),weakResidual=rat.(R,D),energy=rat(E,2*D*D),trial=T)
end
end
