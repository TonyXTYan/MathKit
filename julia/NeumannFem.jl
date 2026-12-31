module NeumannFem
export neumann_fem1d
function integer(x)
    x isa Integer&&!(x isa Bool)&&-1000<=x<=1000||throw(ArgumentError("bounded integer"))
    Int128(x)
end
function vec(a,lo,hi)
    (a isa AbstractVector||a isa Tuple)&&lo<=length(a)<=hi||throw(ArgumentError("bounded shape"))
    Int128[integer(x) for x in a]
end
function rat(a,b=Int128(1))
    g=gcd(a,b);a=div(a,g);b=div(b,g);b==1 ? string(a) : string(a,"/",b)
end
mean_num(u)=first(u)+last(u)+2sum(u[2:end-1])
res(s,b)=[(i==1 ? -s[1] : i==length(s)+1 ? s[end] : s[i-1]-s[i])-v for (i,v) in enumerate(b)]
ck(b)=b||error("internal FEM certificate failure")
function neumann_fem1d(force,mode,left,right,trial=nothing)
    f=vec(force,2,33);n=length(f)-1;N=Int128(n);l,r=integer(left),integer(right)
    mode in ("NN","DN","ND")||throw(ArgumentError("NN, DN, or ND mode required"))
    ln,rn=mode[1]=='N',mode[2]=='N';nn=ln&&rn
    t=trial===nothing ? nothing : vec(trial,n+1,n+1)
    t!==nothing&&((!ln&&t[1]!=l)||(!rn&&t[end]!=r))&&throw(ArgumentError("trial violates Dirichlet value"))
    bd=6N;D=12N^3;ed=72N^4
    F=zeros(Int128,n+1);element=Vector{String}[]
    for i in 1:n
        a,b=2f[i]+f[i+1],f[i]+2f[i+1];F[i]+=a;F[i+1]+=b;push!(element,[rat(a,bd),rat(b,bd)])
    end
    Q=zeros(Int128,n+1);ln&&(Q[1]=bd*l);rn&&(Q[end]=bd*r)
    B=F+Q;comp=nn ? sum(B) : nothing
    assembly=(mode=mode,elementLoads=element,stiffnessDiagonal=[string(i in (1,n+1) ? N : 2N) for i in 1:n+1],stiffnessOffDiagonal=fill(string(-N),n),
        sourceLoads=[rat(x,bd) for x in F],boundaryLoads=[rat(x,bd) for x in Q],loads=[rat(x,bd) for x in B],sourceIntegral=rat(sum(F),bd),compatibilityResidual=nn ? rat(comp,bd) : nothing,constantNullspace=nn)
    nn&&comp!=0&&return merge(assembly,(compatible=false,solution=nothing))
    S=zeros(Int128,n);s=Int128(0)
    if ln
        for i in 1:n;s-=B[i];S[i]=s;end
    else
        for i in n:-1:1;s+=B[i+1];S[i]=s;end
    end
    W=Int128[0];for s in S;push!(W,W[end]+s);end
    offset=nn ? -mean_num(W) : !ln ? D*l : D*r-2N*W[end]
    U=2N.*W.+offset;R=res(S,B)
    ck(all((!ln&&i==1)||(!rn&&i==n+1)||v==0 for (i,v) in enumerate(R)))
    ck(nn ? mean_num(U)==0 : !ln ? U[1]==D*l : U[end]==D*r)
    strain=N*sum(x*x for x in S);work=sum(B.*U);energy=strain-work
    P=[s+2f[i]+f[i+1] for (i,s) in enumerate(S)];push!(P,S[end]-f[end-1]-2f[end])
    ck(all(P[i]-3(f[i]+f[i+1])==P[i+1] for i in 1:n));ck(!ln||P[1]==-bd*l);ck(!rn||P[end]==bd*r)
    err=sum(4f[i]^2+7f[i]*f[i+1]+4f[i+1]^2 for i in 1:n);delta=sum(f[i]+f[i+1] for i in 1:n);ck(err>=0)
    cells=[[rat(U[i],D),rat(P[i],6N^2),rat(-f[i],2N^2),rat(f[i]-f[i+1],6N^2)] for i in 1:n]
    T=nothing
    if t!==nothing
        TS=[6N^2*(t[i+1]-t[i]) for i in 1:n];TE=N*sum(x*x for x in TS)-D*sum(B.*t);variation=N*sum((TS.-S).^2);ck(TE-energy==variation)
        T=(energy=rat(TE,ed),energyGap=rat(TE-energy,ed),variationEnergy=rat(variation,ed),mean=rat(mean_num(t),2N),weakResidual=[rat(x,bd) for x in res(TS,B)])
    end
    merge(assembly,(compatible=true,solution=(values=[rat(x,D) for x in U],slopes=[rat(x,bd) for x in S],weakResidual=[rat(x,bd) for x in R],
        mean=rat(mean_num(U),2N*D),strainEnergy=rat(strain,ed),work=rat(work,ed),energy=rat(energy,ed),referenceCells=cells,referenceDerivatives=[rat(x,bd) for x in P],
        referenceMean=rat(mean_num(U)+N*delta,2N*D),meanZeroReferenceShift=nn ? rat(-delta,24N^3) : nothing,derivativeErrorSquared=rat(err,180N^3),referenceEnergyPrediction=rat(5energy-N*err,360N^4),trial=T)))
end
end
