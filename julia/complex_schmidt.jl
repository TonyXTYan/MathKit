module ComplexSchmidt
export complex_schmidt
function readstate(input)
    input isa AbstractMatrix&&size(input,1)==2&&1<=size(input,2)<=8||throw(ArgumentError("2 × N amplitude matrix"))
    function z(x)
        (x isa Tuple||x isa AbstractVector)&&length(x)==2&&all(v->v isa Integer&&!(v isa Bool)&&-16<=v<=16,x)||throw(ArgumentError("Gaussian integer pair"))
        Complex{Int}(Int(x[1]),Int(x[2]))
    end
    z.(input)
end
pair(z)=[real(z),imag(z)]
rows(x)=[[pair(z) for z in x[i,:]] for i in axes(x,1)]
norm2(v)=sum(abs2,v)
unit(v)=v./sqrt(norm2(v))
function gauge(v,k)
    z=v[k];d=abs(z);u=v.*conj(z)./d;u[k]=complex(d,0);u
end
function complex_schmidt(input)
    A=readstate(input);n=size(A,2);G=A*A';B=transpose(A)*conj(A);a=real(G[1,1]);d=real(G[2,2]);z=G[1,2];t=a+d
    t>0||throw(ArgumentError("zero state"))
    det=a*d-abs2(z);disc=(a-d)^2+4abs2(z)
    minor=sum((abs2(A[1,j]*A[2,k]-A[1,k]*A[2,j]) for j in 1:n for k in j+1:n);init=0)
    det>=0&&minor==det&&sum(real(B[i,i]) for i in 1:n)==t&&sum(abs2,B)==t*t-2det||error("exact Gram certificate")
    rank=det==0 ? 1 : 2;repeat=disc==0;delta=sqrt(Float64(disc));big=(t+delta)/2;small=det/big
    prob=[big/t,small/t];coeff=sqrt.(prob)
    u=repeat ? ComplexF64[1,0] : a>=d ? unit(ComplexF64[delta+a-d,2conj(z)]) : unit(ComplexF64[2z,delta-a+d])
    u0=gauge(u,a>=d ? 1 : 2);u1=gauge([-conj(u0[2]),conj(u0[1])],repeat ? 2 : a<=d ? 1 : 2)
    left=[u0,u1];right=[k<=rank ? vec(transpose(conj(left[k]))*A)./sqrt(k==1 ? big : small) : nothing for k in 1:2]
    normal=A./sqrt(t);term(k)=right[k]===nothing ? zeros(ComplexF64,2,n) : coeff[k].*(left[k]*transpose(right[k]))
    r1=term(1);r2=term(2);reconstructed=r1+r2;full=norm2(normal-reconstructed);re=norm2(normal-r1)
    lo=abs2(sum(conj.(left[1]).*left[2]));ro=rank==2 ? abs2(sum(conj.(right[1]).*right[2])) : 0.
    ne=maximum(abs(norm2(v)-1) for v in vcat(left,right) if v!==nothing)
    full<=1e-24&&abs(re-prob[2])<=1e-12&&lo<=1e-24&&ro<=1e-24&&ne<=1e-12||error("numerical Schmidt certificate unresolved")
    p=t*t-2det;q=t*t;h=gcd(p,q);purity=q÷h==1 ? string(p÷h) : string(p÷h,"/",q÷h)
    entropy=-sum(x*log(x) for x in prob if x>0)
    (gramA=rows(G),gramB=rows(B),normSquared=t,determinantNumerator=det,minorSquareSum=minor,discriminant=disc,rank=rank,repeatedSpectrum=repeat,purity=purity,
     probabilities=prob,coefficients=coeff,left=[pair.(v) for v in left],right=[v===nothing ? nothing : pair.(v) for v in right],rankOne=rows(r1),reconstructed=rows(reconstructed),
     rankOneResidualSquared=re,tailNormSquared=prob[2],fullResidualSquared=full,leftOrthogonalitySquared=lo,rightOrthogonalitySquared=ro,normError=ne,entropyNats=entropy,certificateValid=true)
end
end
